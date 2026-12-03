#include <Rcpp.h>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <vector>
#ifdef __clang__
#pragma clang fp contract(off)
#endif
using namespace Rcpp;

static std::uint64_t edge_key(int from, int to) {
    return (static_cast<std::uint64_t>(from) << 32) | static_cast<std::uint32_t>(to);
}

// Compute S1 in the original neighbour order, using an index for reverse edges.
// S2 uses each cell's weighted incoming plus outgoing degree.
// [[Rcpp::export]]
List fg_cpp_weights_v2(IntegerVector card, IntegerVector to, NumericVector weight) {
    int n = card.size();
    IntegerVector offsets(n + 1);
    NumericVector incoming(n), outgoing(n);
    std::unordered_map<std::uint64_t,double> weight_index;
    weight_index.reserve(weight.size());
    for (int i = 0; i < n; ++i) {
        offsets[i+1] = offsets[i] + card[i];
        for (int e = offsets[i]; e < offsets[i+1]; ++e) {
            int j = to[e] - 1;
            if (j < 0 || j >= n) stop("Invalid neighbour endpoint");
            auto entry = weight_index.emplace(edge_key(i,j), weight[e]);
            if (!entry.second) entry.first->second = 0; // native reverse lookup requires a unique match
            incoming[j] += weight[e];
            outgoing[i] += weight[e];
        }
    }
    double s1 = 0;
    for (int i = 0; i < n; ++i) {
        for (int e = offsets[i]; e < offsets[i+1]; ++e) {
            auto reverse = weight_index.find(edge_key(to[e]-1,i));
            s1 += weight[e]*weight[e];
            if (reverse != weight_index.end()) s1 += weight[e]*reverse->second;
        }
    }
    return List::create(_["offsets"]=offsets, _["degrees"]=outgoing+incoming, _["s1"]=s1,
                        _["row_totals"]=outgoing);
}

// One thread per invocation. Outer fork workers own disjoint groups of genes.
// Scratch is one cell-length vector; only the positions touched by a gene are reset.
// [[Rcpp::export]]
NumericMatrix fg_cpp_rows_v2(IntegerVector genes, IntegerVector expr_p, IntegerVector expr_i,
                          NumericVector values, NumericVector sf, IntegerVector graph_p,
                          IntegerVector to, NumericVector weights, NumericVector degrees,
                          bool raw, double s0, double centered_weight_sum, double n_eff) {
    int n = sf.size();
    NumericMatrix result(genes.size(),4);
    std::vector<double> shifted(n,0);
    bool invalid_sf = false;
    if (!raw) {
        for (double s : sf) if (!R_FINITE(s) || s <= 0) invalid_sf = true;
    }
    for (R_xlen_t g = 0; g < genes.size(); ++g) {
        if (g % 64 == 0) checkUserInterrupt();
        int col = genes[g]-1;
        int start = expr_p[col], end = expr_p[col+1];
        bool invalid_value = false;
        double sum = 0, linear = 0;
        for (int e = start; e < end; ++e) {
            int i = expr_i[e];
            double x = raw ? values[e] : std::log10(values[e]/sf[i] + 0.1) + 1;
            if (!R_FINITE(x)) { invalid_value = true; x = 0; }
            shifted[i] = x;
            sum += x;
            linear += x * degrees[i];
        }
        double mean = sum/n;
        int implicit = n-(end-start);
        double ss = 0, fourth = 0, uncentered = 0;
        bool dense_row = (end-start) > n/2;
        for (int e = start; e < end; ++e) {
            int i = expr_i[e];
            double x = shifted[i], d = x-mean;
            double d2 = d*d;
            ss += d2;
            fourth += d2*d2;
            if (dense_row) continue; // evaluate the centered quadratic directly below
            double lag = 0;
            for (int edge = graph_p[i]; edge < graph_p[i+1]; ++edge) {
                lag += weights[edge] * shifted[to[edge]-1];
            }
            uncentered += x*lag;
        }
        double mean2 = mean*mean;
        ss += implicit*mean2;
        fourth += implicit*mean2*mean2;
        double quadratic = uncentered - mean*linear + mean2*centered_weight_sum;
        if (dense_row) {
            quadratic = 0;
            for (int i = 0; i < n; ++i) {
                double lag = 0;
                for (int edge = graph_p[i]; edge < graph_p[i+1]; ++edge) {
                    lag += weights[edge] * (shifted[to[edge]-1]-mean);
                }
                quadratic += (shifted[i]-mean)*lag;
            }
        }
        for (int e = start; e < end; ++e) shifted[expr_i[e]] = 0;
        result(g,0) = ss > 0 ? (n_eff/s0) * (quadratic/ss) : NA_REAL;
        result(g,1) = ss > 0 ? n*fourth/(ss*ss) : NA_REAL;
        // The upstream test may throw on K=NaN even when I is finite.
        // Use native arithmetic whenever high moments overflow, underflow
        // or near-constant values make centering depend on rounding.
        double original_mean = raw ? mean : mean - 1;
        const double tiny = std::numeric_limits<double>::min();
        int reason = 0;
        if (invalid_sf) reason = 1;
        else if (invalid_value) reason = 2;
        else if (!R_FINITE(ss)) reason = 3;
        else if (ss > 0 && !R_FINITE(result(g,1))) reason = 4;
        else if (ss > 0 && (fourth < tiny || ss*ss < tiny ||
                             !R_FINITE(ss*ss) || !R_FINITE(n*fourth))) reason = 3;
        else if (end > start && ss <= 1e-11*n*std::max(mean2, original_mean*original_mean))
            reason = 5;
        // Randomisation variance can be ill-conditioned for one observed cell.
        // Count numeric nonzeros, including stored +/-0 as zero. Stop after
        // two to avoid a second full scan for ordinary sparse and dense rows.
        if (reason == 0) {
            int n_nonzero = 0;
            for (int e = start; e < end && n_nonzero < 2; ++e)
                if (values[e] != 0.0) ++n_nonzero;
            if (n_nonzero == 1) reason = 6;
        }
        result(g,2) = reason;
        result(g,3) = ss;
    }
    return result;
}
