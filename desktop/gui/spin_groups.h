#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

extern "C" {
#include "../model.h"
}

// Candidate observer groups, not a proof of magnetic equivalence.
inline double ssGroupJ(const SSModel &model, int a, int b)
{
    if (a == b)
        return 0.0;
    return model.J_hz[std::min(a,b)][std::max(a,b)];
}

inline bool ssSameJProfile(const SSModel &model, int a, int b,
                           const std::vector<int> &groups)
{
    int n = int(groups.size());

    for (int cls = 0; cls < n; ++cls)
    {
        std::vector<double> left, right;
        for (int k = 0; k < n; ++k)
        {
            if (groups[k] != cls)
                continue;
            if (k != a) left.push_back(ssGroupJ(model,a,k));
            if (k != b) right.push_back(ssGroupJ(model,b,k));
        }
        if (left.size() != right.size())
            return false;
        std::sort(left.begin(), left.end());
        std::sort(right.begin(), right.end());
        for (size_t k = 0; k < left.size(); ++k)
            if (std::abs(left[k]-right[k]) > 0.001)
                return false;
    }
    return true;
}

inline std::vector<int> ssSuggestGroups(const SSModel &model)
{
    int n = int(model.nspins);
    std::vector<int> groups(n, -1);
    int count = 0;

    // Initial grouping by isotope and chemical shift.
    for (int i = 0; i < n; ++i)
    {
        int matched = -1;
        for (int j = 0; j < i; ++j)
        {
            if (std::abs(model.gamma_mhz_t[i]-model.gamma_mhz_t[j]) < 0.01 &&
                std::abs(model.shift_ppm[i]-model.shift_ppm[j]) < 0.001)
            {
                matched = groups[j];
                break;
            }
        }
        groups[i] = matched < 0 ? count++ : matched;
    }

    // Refine by multisets of couplings into every current group.
    for (int iter = 0; iter < n; ++iter)
    {
        std::vector<int> next(n, -1);
        int nextId = 0;
        for (int i = 0; i < n; ++i)
        {
            int matched = -1;
            for (int j = 0; j < i; ++j)
            {
                if (groups[i] == groups[j] &&
                    ssSameJProfile(model,i,j,groups))
                {
                    matched = next[j];
                    break;
                }
            }
            next[i] = matched < 0 ? nextId++ : matched;
        }
        if (next == groups)
            break;
        groups.swap(next);
    }
    return groups;
}
