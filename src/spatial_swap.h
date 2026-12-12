#pragma once
#include "algorithm.h"
#include <algorithm>
#include <cstdint>
#include <numeric>

namespace spatial_swap {
using Distance = std::int64_t;

inline Distance distance(Point a, Point b) {
    return std::abs(Distance(a.x) - b.x) + std::abs(Distance(a.y) - b.y);
}

struct Pin {
    std::shared_ptr<InstPin> slot;
    Point original, current;
    Distance displacement;
};

// A balanced bounding-box tree on original D-pin coordinates. Leaf size
// affects traversal cost only. Every leaf uses the same exact decision rule.
class Index {
    struct Node {
        Point low, high;
        Distance maxDisplacement = 0;
        int begin, end, maxRank = -1, left = -1, right = -1;
    };
    const std::vector<Pin> &pins;
    std::vector<int> ranks;
    std::vector<Node> nodes;
    std::vector<char> used;

    int build(int begin, int end) {
        const Point first = pins[ranks[begin]].original;
        Node node{first, first, 0, begin, end};
        for (int k = begin; k < end; ++k) {
            int rank = ranks[k];
            const Pin &pin = pins[rank];
            node.low.x = std::min(node.low.x, pin.original.x);
            node.low.y = std::min(node.low.y, pin.original.y);
            node.high.x = std::max(node.high.x, pin.original.x);
            node.high.y = std::max(node.high.y, pin.original.y);
            node.maxDisplacement = std::max(node.maxDisplacement, pin.displacement);
            node.maxRank = std::max(node.maxRank, rank);
        }
        int index = nodes.size();
        nodes.push_back(node);
        if (end - begin > 16) {
            int middle = begin + (end - begin) / 2;
            bool splitX = Distance(node.high.x) - node.low.x >= Distance(node.high.y) - node.low.y;
            std::nth_element(ranks.begin() + begin, ranks.begin() + middle, ranks.begin() + end,
                [&](int a, int b) {
                    return splitX ? pins[a].original.x < pins[b].original.x :
                                    pins[a].original.y < pins[b].original.y;
                });
            int left = build(begin, middle);
            int right = build(middle, end);
            nodes[index].left = left;
            nodes[index].right = right;
        }
        return index;
    }

    void search(int index, int i, Distance &best, int &partner) {
        const Node &node = nodes[index];
        const Pin &a = pins[i];
        if (node.maxRank <= i) return;
        Point nearest(std::clamp(a.original.x, node.low.x, node.high.x),
                      std::clamp(a.original.y, node.low.y, node.high.y));
        // Triangle inequality: an improving partner needs D < d_i + d_j.
        if (distance(a.original, nearest) >= a.displacement + node.maxDisplacement) return;
        if (node.left >= 0) {
            search(node.left, i, best, partner);
            search(node.right, i, best, partner);
            return;
        }
        for (int k = node.begin; k < node.end; ++k) {
            int j = ranks[k];
            if (j <= i || used[j]) continue;
            ++visitedPairs;
            const Pin &b = pins[j];
            Distance before = a.displacement + b.displacement;
            if (distance(a.original, b.original) >= before) continue;
            ++scoredPairs;
            Distance gain = before - distance(a.original, b.current) - distance(b.original, a.current);
            if (gain > best || (gain > 0 && gain == best && j < partner)) {
                best = gain;
                partner = j;
            }
        }
    }

public:
    std::uint64_t visitedPairs = 0, scoredPairs = 0;
    explicit Index(const std::vector<Pin> &ordered) : pins(ordered), used(pins.size()) {
        for (int i = 0; i < int(pins.size()); ++i)
            if (pins[i].displacement > 0) ranks.push_back(i);
        if (!ranks.empty()) build(0, ranks.size());
    }

    void apply() {
        for (int i = 0; i < int(pins.size()) && pins[i].displacement > 0; ++i) {
            if (used[i]) continue;
            Distance best = 0;
            int j = -1;
            search(0, i, best, j);
            if (j < 0) continue;
            auto a = pins[i].slot, b = pins[j].slot;
            auto fromA = a->mapPin.lock(), fromB = b->mapPin.lock();
            a->mapPin = fromB;
            fromB->mapPin = a;
            b->mapPin = fromA;
            fromA->mapPin = b;
            used[i] = used[j] = true;
        }
    }
};

inline std::uint64_t visitedPairs = 0, scoredPairs = 0;
inline void apply(const std::set<std::shared_ptr<Inst>, SharedInstComparator> &group) {
    std::vector<Pin> pins;
    for (const auto &bank : group) {
        for (const auto &slot : bank->pins) {
            Point original = slot->mapPin.lock()->getDPinLocation(), current = slot->getDPinLocation();
            pins.push_back({slot, original, current, distance(original, current)});
        }
    }
    std::sort(pins.begin(), pins.end(), [](const Pin &a, const Pin &b) {
        return a.displacement > b.displacement;
    });
    Index index(pins);
    index.apply();
    visitedPairs += index.visitedPairs;
    scoredPairs += index.scoredPairs;
}
} // namespace spatial_swap
