#include "assignment.h"
#include "spatial_swap.h"
#include "algorithm.h"
#include <algorithm>
#include <set>
#include <thread>
#include "local_timing.h"
#include <cstdlib>
#include <array>

void Solution::refineSameSize(LocalTiming &timing) {
    using Bank = std::shared_ptr<Inst>;
    std::map<Bank, std::vector<std::shared_ptr<Cell>>, SharedInstComparator> choices;
    const bool isolatePair = std::getenv("MBFF_ONLY_FF43_TO_FF42") != nullptr;
    for (const auto &group : clockGroups) {
        for (const auto &inst : group) {
            auto old = inst->getType();
            for (const auto &cell : cells) {
                if (isolatePair && (old->name != "FF43" || cell->name != "FF42")) continue;
                if (cell == old || old->pins.size() < 2 || cell->pins.size() != old->pins.size() ||
                    cell->oriWidth != old->oriWidth || cell->oriHeight != old->oriHeight) continue;
                bool sameD = std::equal(old->pins.begin(), old->pins.end(), cell->pins.begin(),
                    [](const DQPin &a, const DQPin &b){ return a.dPinLocation == b.dPinLocation; });
                if (sameD) choices[inst].push_back(cell);
            }
        }
    }
    std::cout << "Eligible banks: " << choices.size() << std::endl;
    if (choices.empty()) return;
    int accepted = 0;
    std::map<std::pair<std::string,std::string>, int> transitions;
    for (const auto &[bank, candidates] : choices) {
        auto old = bank->getType(), best = old;
        double bestDelta = 0;
        for (auto candidate : candidates) {
            double delta = alpha * timing.change(bank,candidate) + beta * (candidate->power - old->power);
            timing.change(bank,old);
            if (delta < bestDelta - 1e-9) {
                bestDelta = delta;
                best = candidate;
            }
        }
        timing.change(bank,best);
        if (best != old) {
            ++accepted;
            ++transitions[{old->name,best->name}];
        }
    }
    std::cout << "Accepted banks: " << accepted << std::endl;
    for (auto &[pair, count] : transitions)
        std::cout << pair.first << " -> " << pair.second << ": " << count << std::endl;
}

// A bidder carries one original logical D/Q pair through the existing
// capacity and clock-group matcher. Its pins retain their original owners.
std::vector<std::shared_ptr<Inst>> Solution::bitBidders() const {
    std::vector<std::shared_ptr<Inst>> bidders;
    bidders.reserve(initInstPins.size());
    for (const auto &pin : initInstPins) {
        const auto owner = pin->inst.lock();
        Point origin = graph.getSiteLoc(pin->getDPinLocation() - cells1b->pins[0].dPinLocation);
        auto bit = std::make_shared<Inst>(cells1b, origin);
        bit->pins.push_back(pin);
        bit->setGroupId(owner->getGroupId());
        bit->totalEstimateCriticalPathCnt = owner->totalEstimateCriticalPathCnt;
        bit->totalCritcal = 1 + pin->affectPins.size();
        bit->initNegativeSlack = std::min(0.0, pin->initSlack);
        bidders.push_back(bit);
    }
    return bidders;
}

void Solution::swap(std::set<std::shared_ptr<Inst>, SharedInstComparator> &group) {
    spatial_swap::apply(group);
}

void Solution::tessellation(CandidateBatch &batch) {
    const auto &cell = batch.cell;
    std::vector<int> rightEdge(graph.yCount, 0);
    for (int x = 0; x < graph.xCount; x++) {
        for (int y = 0; y < graph.yCount; y++) {
            int left=construction==Construction::Mirror ? graph.xCount-cell->width-x : x;
            if (left<0) break;
            Point pos(left, y);
            if (rightEdge[y] > x || !canPlace(cell, pos)) continue;
            // The scan advances in x. For each row, only the last temporary
            // rectangle can still extend into the candidate footprint.
            if (std::any_of(rightEdge.begin() + y, rightEdge.begin() + y + cell->height,
                            [x](int end) { return end > x; })) continue;
            const int index = batch.sites.size();
            batch.sites.push_back({pos, nullptr});
            for (int row = y; row < y + cell->height; ++row) {
                rightEdge[row] = x + cell->width;
                for (int col = left; col < left + cell->width; ++col)
                    batch.at(col, row) = index;
            }
            y += cell->height - 1;
        }
    }
    // Reserve the original scan-order identities even for sites never claimed.
    gInstIndex += batch.sites.size();
    gInstPinIndex += batch.sites.size() * cell->pins.size();
}

void Solution::run() {
    if (needTns) {
        initCalculateSlack();
    }
    std::vector<std::shared_ptr<Inst>> tessellationInsts;
    std::vector<std::shared_ptr<Inst>> isolate;
    std::vector<std::shared_ptr<Cell>> bestCells;
    if (cells4b->scorePerBit <
        std::min(cells2b->scorePerBit, cells1b->scorePerBit)) {
        bestCells.emplace_back(cells4b);
    }
    if (cells2b->scorePerBit < cells1b->scorePerBit) {
        bestCells.emplace_back(cells2b);
    }
    bestCells.emplace_back(cells1b);

    const bool perBit = construction == Construction::PerBit;
    const auto bits = perBit ? bitBidders() : std::vector<std::shared_ptr<Inst>>{};
    const auto &sources = perBit ? bits : initInsts;
    auto collectUnmatched = [&] {
        isolate.clear();
        for (const auto &source : sources)
            if (source->potential.empty()) isolate.push_back(source);
    };

    int strideX = graph.xCount, strideY = graph.yCount;
    for (auto bestCell : bestCells) {
        strideX = std::min(strideX, bestCell->width);
        strideY = std::min(strideY, bestCell->height);

        CandidateBatch batch(bestCell);
        tessellation(batch);

        int isolateSize = 0;
        int neighborLen = maxBankingLen / 12, deltaLen = graph.siteHeight;
        while (true) {
            collectUnmatched();
            int nowSize = isolate.size();
            if (isolateSize >= nowSize && isolateSize - nowSize < 10) {
                break;
            }
            isolateSize = nowSize;

            matchingFast(isolate, neighborLen, strideX, strideY, batch);

            purify(batch.active);

            if (neighborLen + deltaLen < maxBankingLen / 6) {
                neighborLen += deltaLen;
            }
        }

        mergingUnfull(batch.active);
        const auto claimed = batch.active.size();
        removeNoPotentialInsts(batch.active);
        std::cout << "sites reserved " << batch.sites.size() << " claimed " << claimed << " committed " << batch.active.size() << "\n";
        for (auto &inst : batch.active) {
            const Point pos = inst->getPos();
            const int pinBase = batch.firstPin + batch.at(pos.x, pos.y) * inst->getNumPins();
            for (int pin = 0; pin < inst->getNumPins(); ++pin)
                inst->pins.emplace_back(std::make_shared<InstPin>(inst, pin, pinBase + pin));
            place(inst, pos, 1);
        }
        tessellationInsts.insert(tessellationInsts.end(), batch.active.begin(), batch.active.end());
    }

    collectUnmatched();
    isolateRelocate(isolate, tessellationInsts);

    generateSolution(tessellationInsts);
    if (perBit) {
        int split = 0;
        for (const auto &source : initInsts) {
            std::set<Inst*> homes;
            for (const auto &pin : source->pins)
                homes.insert(pin->mapPin.lock()->inst.lock().get());
            if (homes.size() > 1) ++split;
        }
        std::cout << "bit construction: " << bits.size() << " bidders, " << split
                  << " original banks split before refinement\n";
    }

    for (auto &group : clockGroups) {
        for (int i = 0; i <= 2; i++) {
            swap(group);
            if (needRelocate) {
                relocateGroup(group);
            }
        }
    }
    std::cout << "spatial visited " << spatial_swap::visitedPairs << " scored " << spatial_swap::scoredPairs << "\n";
}

void Solution::mergingUnfull(
    std::vector<std::shared_ptr<Inst>> &tessellationInsts) {
    std::vector<std::vector<std::shared_ptr<Inst>>> unfullGroups;
    unfullGroups.resize(clockGroups.size());
    for (auto &inst : tessellationInsts) {
        if (inst->getGroupId() != -1 && inst->usedPinCnts < inst->getNumPins()) {
            unfullGroups[inst->getGroupId()].emplace_back(inst);
        }
    }

    for (auto &group : unfullGroups) {
        if (group.size() < 2) {
            continue;
        }
        mergingGroup(group);
    }
}

void Solution::mergingGroup(std::vector<std::shared_ptr<Inst>> &tesselGroup) {
    int maxBankSize = maxBankingLen / 8;
    struct GraphEdge {
        std::shared_ptr<Inst> from, to;
        int weight;
        GraphEdge(std::shared_ptr<Inst> f, std::shared_ptr<Inst> t, int w)
            : from(f), to(t), weight(w) {}
    };

    std::vector<GraphEdge> edges;

    for (size_t i = 0; i < tesselGroup.size(); ++i) {
        for (size_t j = i + 1; j < tesselGroup.size(); ++j) {
            int weight = calcInstBankWeight(tesselGroup[i], tesselGroup[j]);
            if (weight > maxBankSize) {
                continue;
            }
            edges.emplace_back(tesselGroup[i], tesselGroup[j], weight);
        }
    }

    std::sort(edges.begin(), edges.end(),
              [](const GraphEdge &a, const GraphEdge &b) {
                  if (a.weight != b.weight) {
                      return a.weight < b.weight;
                  }
                  if (a.from->uniqueId != b.from->uniqueId) {
                      return a.from->uniqueId < b.from->uniqueId;
                  }
                  return a.to->uniqueId < b.to->uniqueId;
              });

    for (auto edge : edges) {
        if (edge.from->usedPinCnts == edge.from->getNumPins() ||
            edge.to->usedPinCnts == edge.to->getNumPins()) {
            continue;
        }
        if (edge.from->usedPinCnts == 0 || edge.to->usedPinCnts == 0) {
            continue;
        }
        auto inst1 = edge.from;
        auto inst2 = edge.to;
        if (inst1->getType()->scorePerBit < inst2->getType()->scorePerBit) {
            std::swap(inst1, inst2);
        } else if (inst1->getType()->scorePerBit == inst2->getType()->scorePerBit &&
                   inst1->getNumPins() - inst1->usedPinCnts <
                       inst2->getNumPins() - inst2->usedPinCnts) {
            std::swap(inst1, inst2);
        }

        // The loop moves members between sets, so iterate a snapshot.
        const std::vector<std::shared_ptr<Inst>> validPotentials(inst1->potential.begin(), inst1->potential.end());
        for (auto &inst : validPotentials) {
            if (inst2->usedPinCnts + inst->getNumPins() <= inst2->getNumPins()) {
                inst2->potential.insert(inst);
                inst2->usedPinCnts += inst->getNumPins();
                inst->potential.clear();
                inst->potential.insert(inst2);
                inst1->potential.erase(inst);
                inst1->usedPinCnts -= inst->getNumPins();
            }
        }
    }
}

void Solution::claimFullPacks(const std::vector<std::shared_ptr<Inst>> &insts,
                              const std::vector<std::vector<int>> &candidates, CandidateBatch &batch) {
    const int capacity=batch.cell->pins.size();
    if (capacity>4) return;
    struct Pack {
        long long cost=std::numeric_limits<long long>::max();
        std::array<int,4> members{};
        int count=0;
    };
    struct Offer { int site,group; Pack pack; };
    std::vector<std::vector<int>> bidders(batch.sites.size());
    for (int i=0;i<int(insts.size());++i) {
        auto choices=candidates[i];
        std::sort(choices.begin(),choices.end());
        choices.erase(std::unique(choices.begin(),choices.end()),choices.end());
        for (int site:choices) bidders[site].push_back(i);
    }
    std::vector<Offer> offers;
    for (int site=0;site<int(bidders.size());++site) {
        // A 0/1 knapsack per clock group and site finds a full bid at minimum
        // total bit-weighted displacement. A source FF stays indivisible.
        std::map<int,std::array<Pack,5>> states;
        Point center=graph.getLoc(batch.sites[site].pos+Point(batch.cell->width/2,batch.cell->height/2));
        for (int id:bidders[site]) {
            const auto &inst=insts[id];
            auto &dp=states[inst->getGroupId()];
            dp[0].cost=0;
            int width=inst->getNumPins();
            long long cost=static_cast<long long>(width)*center.distance(graph.getLoc(inst->getCenterPos()));
            for (int n=capacity;n>=width;--n) {
                const Pack &prev=dp[n-width];
                if (prev.cost==std::numeric_limits<long long>::max() || prev.cost+cost>=dp[n].cost) continue;
                dp[n]=prev;
                dp[n].cost+=cost;
                dp[n].members[dp[n].count++]=id;
            }
        }
        for (const auto &[group,dp]:states)
            if (dp[capacity].count) offers.push_back({site,group,dp[capacity]});
    }
    std::sort(offers.begin(),offers.end(),[](const Offer &a,const Offer &b) {
        return std::tie(a.pack.cost,a.site,a.group)<std::tie(b.pack.cost,b.site,b.group);
    });
    int awarded=0;
    for (const Offer &offer:offers) {
        auto &site=batch.sites[offer.site];
        if (site.inst) continue;
        auto begin=offer.pack.members.begin(), end=begin+offer.pack.count;
        if (std::any_of(begin,end,[&](int i){return !insts[i]->potential.empty();})) continue;
        site.inst=std::make_shared<Inst>(batch.cell,site.pos,batch.firstInst+offer.site);
        site.inst->setGroupId(offer.group);
        site.inst->usedPinCnts=capacity;
        for (auto it=begin;it!=end;++it) {
            site.inst->potential.insert(insts[*it]);
            insts[*it]->potential.insert(site.inst);
        }
        batch.active.push_back(site.inst);
        ++awarded;
    }
    std::cout<<"full packs offered "<<offers.size()<<" awarded "<<awarded<<"\n";
}

void Solution::matchingFast(std::vector<std::shared_ptr<Inst>> &insts,
                            int maxRadius, int strideX, int strideY, CandidateBatch &batch) {

    std::vector<std::vector<int>> candidates(insts.size());
    // Keep bit proposals local, including when the area weight implies a die-wide radius.
    if (construction == Construction::PerBit)
        maxRadius = std::min(maxRadius, 4 * (batch.cell->width * graph.siteWidth +
                                             batch.cell->height * graph.siteHeight));
    int maxX = std::min(graph.xCount - 1, maxRadius / graph.siteWidth);
    int maxY = std::min(graph.yCount - 1, maxRadius / graph.siteHeight);

    auto run_thread = [&](int threadIdx) {
        for (size_t instId = threadIdx; instId < insts.size();
             instId += numThreads) {
            auto inst = insts[instId];
            Point centerPos = inst->getCenterPos();
            int sx = std::max(0, centerPos.x - maxX);
            int sy = std::max(0, centerPos.y - maxY);
            int ex = std::min(graph.xCount - 1, centerPos.x + maxX);
            int ey = std::min(graph.yCount - 1, centerPos.y + maxY);

            double newRadiusBySlack =
                0.5 * (inst->getType()->scorePerBit - cells4b->scorePerBit) /
                alpha / displacementDelay;

            if (needTns) {
                if (inst->initNegativeSlack < -1 ||
                    inst->totalCritcal * 1000 > (int)insts.size()) {
                    newRadiusBySlack /= (double)inst->totalCritcal / 4.0;
                }
            } else {
                if (inst->totalEstimateCriticalPathCnt * 1000 > (int)insts.size()) {
                    newRadiusBySlack /=
                        (double)inst->totalEstimateCriticalPathCnt / 4.0;
                }
            }

            int newRadiusX = (int)newRadiusBySlack / graph.siteWidth;
            int newRadiusY = (int)newRadiusBySlack / graph.siteHeight;

            sx = std::max(sx, centerPos.x - newRadiusX);
            sy = std::max(sy, centerPos.y - newRadiusY);
            ex = std::min(ex, centerPos.x + newRadiusX);
            ey = std::min(ey, centerPos.y + newRadiusY);

            for (int x = sx; x <= ex;
                 x += std::max(1, std::min(strideX, ex - x))) {
                for (int y = sy; y <= ey;
                     y += std::max(1, std::min(strideY, ey - y))) {
                    const int site = batch.at(x, y);
                    if (site < 0) continue;
                    auto offset = Point(x, y) - centerPos;
                    if (abs(offset.x) * graph.siteWidth +
                            abs(offset.y) * graph.siteHeight >
                        maxRadius)
                        continue;
                    const auto &target = batch.sites[site].inst;
                    if (target && target->getGroupId() != -1 &&
                        (target->getGroupId() != inst->getGroupId() ||
                         target->usedPinCnts + inst->getNumPins() > target->getNumPins())) continue;
                    candidates[instId].push_back(site);
                }
            }
        }
    };

    std::vector<std::thread> threads;
    for (int i = 0; i < numThreads; i++) {
        threads.emplace_back(std::thread(run_thread, i));
    }
    for (auto &thread : threads) {
        thread.join();
    }

    if (construction==Construction::FullPacks && batch.active.empty() && batch.cell->pins.size()>1)
        claimFullPacks(insts,candidates,batch);
    for (size_t instId = 0; instId < insts.size(); instId++) {
        auto inst = insts[instId];
        if (!inst->potential.empty()) continue;
        auto centerPos = inst->getCenterPos();
        long long minDist = std::numeric_limits<long long>::max();
        int best = -1;
        for (int index : candidates[instId]) {
            const auto &site = batch.sites[index];
            const auto &potentialInst = site.inst;
            if (potentialInst && potentialInst->getGroupId() != -1 &&
                potentialInst->usedPinCnts + inst->getNumPins() >
                    potentialInst->getNumPins()) {
                continue;
            }
            Point siteCenter=site.pos+Point(batch.cell->width/2,batch.cell->height/2);
            long long dist=centerPos.distance(siteCenter);
            if (construction == Construction::PerBit) {
                const auto bit = inst->pins.front();
                const auto origin = graph.getLoc(site.pos);
                const auto d = bit->getDPinLocation(), q = bit->getQPinLocation();
                dist = std::numeric_limits<long long>::max();
                for (const auto &slot : batch.cell->pins) {
                    const auto cost = (origin + slot.dPinLocation).distance(d) +
                                      (origin + slot.qPinLocation).distance(q);
                    dist = std::min(dist, static_cast<long long>(cost));
                }
            }
            if (construction==Construction::PhysicalDistance)
                dist=graph.getLoc(centerPos).distance(graph.getLoc(siteCenter));
            if (construction==Construction::NetAnchor) {
                const auto &anchors=netAnchors.at(inst->uniqueId);
                Point origin=graph.getLoc(siteCenter-Point(inst->getSize().x/2,inst->getSize().y/2));
                long long displacement=graph.getLoc(centerPos).distance(graph.getLoc(siteCenter));
                dist=displacement*std::max<size_t>(1,anchors.size());
                for (auto target:anchors) dist+=origin.distance(target);
            }
            if (dist < minDist) {
                minDist = dist;
                best = index;
            }
        }
        if (best >= 0) {
            auto &site = batch.sites[best];
            auto &bestInst = site.inst;
            if (!bestInst) {
                bestInst = std::make_shared<Inst>(batch.cell, site.pos, batch.firstInst + best);
                bestInst->setGroupId(-1);
                batch.active.push_back(bestInst);
            }
            inst->potential.insert(bestInst);
            bestInst->potential.insert(inst);
            bestInst->usedPinCnts += inst->getNumPins();
        }
    }
    std::sort(batch.active.begin(), batch.active.end(), SharedInstComparator{});
}

void Solution::purify(std::vector<std::shared_ptr<Inst>> &tessellationInsts) {
    for (auto &inst : tessellationInsts) {
        if (inst->getGroupId() != -1) {
            continue;
        }

        std::map<int, int> groupCount;
        std::map<int, int> groupDistance;
        std::vector<std::shared_ptr<Inst>> selection;

        for (auto &potentialInst : inst->potential) {
            int groupId = potentialInst->getGroupId();
            if (groupCount.find(groupId) == groupCount.end()) {
                groupCount[groupId] = 0;
                groupDistance[groupId] = 0;
            }
            groupCount[groupId] += potentialInst->getNumPins();
            groupDistance[groupId] += getInstsDistance(inst, potentialInst);
        }

        int maxPinCount = 0;
        int bestGroupId = -1;
        for (const auto &[groupId, count] : groupCount) {
            if (count > maxPinCount) {
                maxPinCount = count;
                bestGroupId = groupId;
            } else if (count == maxPinCount) {
                if (groupDistance[groupId] < groupDistance[bestGroupId]) {
                    bestGroupId = groupId;
                }
            }
        }

        if (maxPinCount > inst->getNumPins()) {
            std::vector<std::shared_ptr<Inst>> newPotential;
            for (auto potentialInst : inst->potential) {
                if (potentialInst->getGroupId() == bestGroupId) {
                    newPotential.emplace_back(potentialInst);
                }
            }
            std::sort(newPotential.begin(), newPotential.end(),
                      [&](const std::shared_ptr<Inst> &a,
                          const std::shared_ptr<Inst> &b) {
                          return getInstsDistance(inst, a) <
                                 getInstsDistance(inst, b);
                      });

            int totalPinsCnt = 0;
            for (auto potentialInst : newPotential) {
                if (totalPinsCnt == inst->getNumPins()) {
                    break;
                }
                if (totalPinsCnt + potentialInst->getNumPins() <=
                    inst->getNumPins()) {
                    selection.emplace_back(potentialInst);
                    totalPinsCnt += potentialInst->getNumPins();
                }
            }
        } else {
            for (auto &potentialInst : inst->potential) {
                if (potentialInst->getGroupId() == bestGroupId) {
                    selection.emplace_back(potentialInst);
                }
            }
        }

        for (auto &potentialInst : inst->potential) {
            if (std::find(selection.begin(), selection.end(), potentialInst) ==
                selection.end()) {
                potentialInst->potential.clear();
            }
        }

        inst->potential.clear();
        inst->potential.insert(selection.begin(), selection.end());
        inst->setGroupId(bestGroupId);

        inst->usedPinCnts = 0;
        for (auto &potentialInst : selection) {
            inst->usedPinCnts += potentialInst->getNumPins();
        }
    }
}

void Solution::removeNoPotentialInsts(
    std::vector<std::shared_ptr<Inst>> &tessellationInsts) {
    for (auto &inst : tessellationInsts) {
        if (inst->usedPinCnts < inst->getNumPins()) {
            for (auto &potentialInst : inst->potential) {
                potentialInst->potential.clear();
            }
        }
    }

    tessellationInsts.erase(
        std::remove_if(tessellationInsts.begin(), tessellationInsts.end(),
                       [](const std::shared_ptr<Inst> &inst) {
                           return inst->usedPinCnts < inst->getNumPins();
                       }),
        tessellationInsts.end());
}

std::optional<Point> Solution::nearestLegalOrigin(const std::shared_ptr<Cell> &cell, Point origin) const {
    const int lastX = graph.xCount - cell->width, lastY = graph.yCount - cell->height;
    if (lastX < 0 || lastY < 0) return std::nullopt;
    const long long sx = graph.siteWidth, sy = graph.siteHeight;
    auto dx = [&](int x) { return std::abs(static_cast<long long>(x) - origin.x) * sx; };
    auto dy = [&](int y) { return std::abs(static_cast<long long>(y) - origin.y) * sy; };
    long long best = std::numeric_limits<long long>::max();
    std::optional<Point> result;
    auto consider = [&](int x, int y) {
        const auto distance = dx(x) + dy(y);
        if (distance < best && canPlace(cell, Point(x,y))) {
            best = distance;
            result = Point(x,y);
        }
    };

    // Scan each diamond by x, then y, to break distance ties. Every site
    // outside the first nonempty diamond is strictly farther away.
    if (lastX > 0 && lastY > 0) {
        const auto farthest = std::max(dx(0),dx(lastX-1)) + std::max(dy(0),dy(lastY-1));
        for (long long radius = std::max(sx,sy); ; radius *= 2) {
            const auto left = std::max(0LL, origin.x - radius/sx);
            const auto right = std::min<long long>(lastX-1, origin.x + radius/sx);
            for (auto x = left; x <= right; ++x) {
                const auto reach = (radius - dx(x))/sy;
                const auto low = std::max(0LL, origin.y - reach);
                const auto high = std::min<long long>(lastY-1, origin.y + reach);
                for (auto y = low; y <= high; ++y) consider(x,y);
            }
            if (result) return result;
            if (radius >= farthest) break;
        }
    }

    // Check the last row and column only when no interior site is legal.
    for (int x = 0; x < lastX; ++x) consider(x,lastY);
    for (int y = 0; y <= lastY; ++y) consider(lastX,y);
    return result;
}

void Solution::isolateRelocate(
    std::vector<std::shared_ptr<Inst>> &isolate,
    std::vector<std::shared_ptr<Inst>> &tessellationInsts) {
    for (auto &inst : isolate) {
        std::shared_ptr<Cell> betterCell = nullptr;
        switch (inst->getNumPins()) {
            case 1: betterCell = cells1b; break;
            case 2: betterCell = cells2b; break;
            case 4: betterCell = cells4b; break;
            default: continue;
        }
        auto site = nearestLegalOrigin(betterCell, inst->getPos());
        if (!site) {
            std::cerr << "no legal site for remaining flip-flop\n";
            std::exit(3);
        }
        const Point bestPos = *site;
        auto newInst = std::make_shared<Inst>(betterCell, bestPos);
        for (int i = 0; i < newInst->getNumPins(); i++) {
            newInst->pins.emplace_back(
                std::make_shared<InstPin>(newInst, i));
        }
        newInst->setGroupId(inst->getGroupId());
        newInst->potential.insert(inst);
        inst->potential.insert(newInst);
        place(newInst, bestPos, 1);
        tessellationInsts.emplace_back(newInst);
    }
}

void Solution::generateSolution(
    std::vector<std::shared_ptr<Inst>> &tessellationInsts) {

    int totalGroup = clockGroups.size();
    clockGroups.clear();
    clockGroups.resize(totalGroup);

    for (auto inst : tessellationInsts) {
        std::vector<std::shared_ptr<InstPin>> bits;
        for (const auto &bidder : inst->potential)
            bits.insert(bits.end(), bidder->pins.begin(), bidder->pins.end());
        if (bits.size() != inst->pins.size()) throw std::logic_error("incomplete bank");
        std::vector<int> slots(bits.size());
        std::iota(slots.begin(), slots.end(), 0);
        if (construction == Construction::PerBit && bits.size() > 1) {
            std::vector<std::vector<double>> costs(bits.size(), std::vector<double>(bits.size()));
            for (size_t i = 0; i < bits.size(); ++i)
                for (size_t j = 0; j < bits.size(); ++j)
                    costs[i][j] = bits[i]->distance(inst->pins[j]);
            slots = minimumCostAssignment(costs);
        }
        for (size_t i = 0; i < bits.size(); ++i) {
            const auto &slot = inst->pins[slots[i]];
            bits[i]->mapPin = slot;
            slot->mapPin = bits[i];
        }
        inst->potential.clear();
        clockGroups[inst->getGroupId()].insert(inst);
    }
}

int Solution::relocateGroup(
    std::set<std::shared_ptr<Inst>, SharedInstComparator> &group) {
    int relocateCnt = 0;
    std::vector<std::shared_ptr<Inst>> groupVec(group.begin(), group.end());
    for (auto inst : groupVec) {
        inst->setDis2BankedFF(getDis2BankedFF(inst));
    }
    std::sort(groupVec.begin(), groupVec.end(),
              [this](const std::shared_ptr<Inst> &l,
                     const std::shared_ptr<Inst> &r) {
                  return l->getDis2BankedFF() > r->getDis2BankedFF();
              });

    std::vector<std::shared_ptr<Inst>> toDel, toAdd;
    for (auto inst : groupVec) {
        Point center(0, 0);
        std::vector<int> xCoords, yCoords;

        Point placeCenter(0, 0);
        for (int i = 0; i < inst->getNumPins(); i++) {
            if (inst->pins[i]->mapPin.lock() != nullptr) {
                auto pinPos =
                    inst->pins[i]->mapPin.lock()->getQPinLocation();
                xCoords.emplace_back(pinPos.x);
                yCoords.emplace_back(pinPos.y);
            }
            placeCenter =
                placeCenter + inst->getType()->pins[i].qPinLocation;
        }
        placeCenter = Point(placeCenter.x / inst->getNumPins(),
                            placeCenter.y / inst->getNumPins());

        std::sort(xCoords.begin(), xCoords.end());
        std::sort(yCoords.begin(), yCoords.end());
        if (xCoords.size() % 2 == 0) {
            center.x = (xCoords[xCoords.size() / 2 - 1] +
                        xCoords[xCoords.size() / 2]) / 2;
        } else {
            center.x = xCoords[xCoords.size() / 2];
        }
        if (yCoords.size() % 2 == 0) {
            center.y = (yCoords[yCoords.size() / 2 - 1] +
                        yCoords[yCoords.size() / 2]) / 2;
        } else {
            center.y = yCoords[yCoords.size() / 2];
        }
        placeCenter = center - placeCenter;
        placeCenter = graph.getSiteLoc(placeCenter);

        long long bestLength = 0;
        Point bestPos = inst->getPos();
        Point bestCenter = getInstCenter(inst);
        std::shared_ptr<Cell> bestCell = inst->getType();
        bestLength = getDis2BankedFF(inst);

        place(inst, inst->getPos(), -1);
        int dis2center = getInst2PointDistanceByCenter(inst, center);
        int nbrX_center = 1 + dis2center / graph.siteWidth;
        int nbrY_center = 1 + dis2center / graph.siteHeight;

        int nbrX_pin =
            1 + bestLength / inst->getNumPins() / graph.siteWidth;
        int nbrY_pin =
            1 + bestLength / inst->getNumPins() / graph.siteHeight;

        int nbrX = std::max(nbrX_center, nbrX_pin);
        int nbrY = std::max(nbrY_center, nbrY_pin);

        std::vector<std::shared_ptr<Cell>> replaceCells = replaceCells4b;
        if (inst->getNumPins() == 1) {
            replaceCells = replaceCells1b;
        } else if (inst->getNumPins() == 2) {
            replaceCells = replaceCells2b;
        } else if (inst->getNumPins() == 4) {
            replaceCells = replaceCells4b;
        } else {
            exit(0);
        }

        const int left = std::max(0, placeCenter.x - nbrX);
        const int right = std::min(graph.xCount - 1, placeCenter.x + nbrX);
        const int low = std::max(0, placeCenter.y - nbrY);
        const int high = std::min(graph.yCount - 1, placeCenter.y + nbrY);
        struct AxisCosts { std::vector<long long> x, y; };
        std::vector<AxisCosts> costs(replaceCells.size());
        if (left <= right && low <= high) {
            // Manhattan distance separates by axis for a fixed pin assignment.
            for (size_t j = 0; j < replaceCells.size(); ++j) {
                const auto &cell = replaceCells[j];
                auto &cost = costs[j];
                cost.x.resize(right - left + 1);
                cost.y.resize(high - low + 1);
                for (int i = 0; i < inst->getNumPins(); ++i) {
                    const Point pin = inst->pins[i]->mapPin.lock()->getDPinLocation();
                    const auto offset = cell->pins[i].dPinLocation;
                    const long long targetX = static_cast<long long>(pin.x) - offset.x - graph.lowerLeftLoc.x;
                    const long long targetY = static_cast<long long>(pin.y) - offset.y - graph.lowerLeftLoc.y;
                    for (int x = left; x <= right; ++x)
                        cost.x[x-left] += std::abs(static_cast<long long>(x)*graph.siteWidth - targetX);
                    for (int y = low; y <= high; ++y)
                        cost.y[y-low] += std::abs(static_cast<long long>(y)*graph.siteHeight - targetY);
                }
            }
        }
        for (int x = left; x <= right; ++x) {
            for (int y = low; y <= high; ++y) {
                Point pos(x,y);
                for (size_t j = 0; j < replaceCells.size(); ++j) {
                    const auto &cell = replaceCells[j];
                    const auto len = costs[j].x[x-left] + costs[j].y[y-low];
                    if ((bestLength >= 0 && len > bestLength) || !canPlace(cell, pos)) continue;
                    Point tmpCenter = graph.getLoc(pos) + Point(cell->oriWidth / 2, cell->oriHeight / 2);
                    if (len == bestLength && !(pos == bestPos)) {
                        int dis = center.distance(tmpCenter);
                        if (dis <
                            getInstCenter(inst).distance(bestCenter)) {
                            bestPos = pos;
                            bestCenter = tmpCenter;
                            bestCell = cell;
                        }
                    }
                    if (len < bestLength || bestLength < 0) {
                        bestLength = len;
                        bestPos = pos;
                        bestCenter = tmpCenter;
                        bestCell = cell;
                    }
                }
            }
        }

        if (!(inst->getPos() == bestPos)) {
            relocateCnt++;
        }
        if (bestCell != inst->getType()) {
            auto newInst = std::make_shared<Inst>(bestCell, bestPos);
            newInst->setGroupId(inst->getGroupId());
            for (int i = 0; i < newInst->getNumPins(); i++) {
                auto newPin = std::make_shared<InstPin>(newInst, i);
                newInst->pins.emplace_back(newPin);
                auto initFFpin = inst->pins[i]->mapPin.lock();
                newPin->mapPin = initFFpin;
                initFFpin->mapPin = newPin;
            }
            place(newInst, bestPos, 1);
            toDel.emplace_back(inst);
            toAdd.emplace_back(newInst);
        } else {
            place(inst, bestPos, 1);
        }
    }

    for (auto inst : toDel) {
        group.erase(inst);
    }
    for (auto inst : toAdd) {
        group.emplace(inst);
    }

    return relocateCnt;
}

void Solution::initCalculateSlack() {
    for (auto &inst : initInsts) {
        inst->initNegativeSlack = 0.0;
        inst->totalCritcal = 1;
        for (int i = 0; i < inst->getNumPins(); i++) {
            auto pin = inst->pins[i];
            for (auto affectPin : pin->affectPins) {
                inst->initNegativeSlack +=
                    std::min(0.0, affectPin.lock()->initSlack);
            }
            inst->totalCritcal += pin->affectPins.size();
        }
    }
}
