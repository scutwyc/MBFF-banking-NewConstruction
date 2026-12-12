#pragma once
#include "algorithm.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

// Pin-level timing graph. Each gate input feeds each gate output at zero
// internal delay. A wire contributes displacementDelay times Manhattan length.
class LocalTiming {
    struct Edge { int pin; bool wire; };
    struct Node {
        Parser::Inst *original;
        int pin;
        std::shared_ptr<InstPin> mapped;
        std::shared_ptr<InstPin> logical;
        std::vector<Edge> incoming, outgoing;
        bool sourceQ = false, primary = false, endpoint = false, queued = false;
        int rank = 0;
        double arrival = 0, required = 0;
        Point location(bool initial) const {
            if (initial || !mapped) return original->getPinLocation(pin);
            return sourceQ ? mapped->getQPinLocation() : mapped->getDPinLocation();
        }
    };
    std::vector<Node> nodes;
    std::map<Parser::Inst*,int> first;
    std::map<Inst*,std::vector<int>> drivers;
    std::map<Inst*,std::vector<int>> sinks;
    std::vector<int> order;
    std::map<InstPin*,std::pair<int,int>> logicalNodes;
    std::vector<std::pair<int,double>> changedArrivals;

    double arrival(int index, bool initial) const {
        auto &n = nodes[index];
        if (n.primary) return 0;
        if (n.sourceQ) return initial ? n.original->instType->qPinDelay :
                                         n.mapped->inst.lock()->getType()->qQinDelay;
        double latest = -std::numeric_limits<double>::infinity();
        auto pos = n.location(initial);
        for (auto edge : n.incoming) {
            auto &from = nodes[edge.pin];
            double wire = edge.wire ? displacementDelay * pos.distance(from.location(initial)) : 0;
            latest = std::max(latest, from.arrival + wire);
        }
        return latest;
    }
    void connect(int from, int to, bool wire) {
        nodes[from].outgoing.push_back({to,wire});
        nodes[to].incoming.push_back({from,wire});
    }
public:
    LocalTiming(Parser::Problem &problem, const std::vector<std::shared_ptr<InstPin>> &pins) {
        for (auto &inst : problem.insts) {
            first[inst.get()] = nodes.size();
            for (size_t i = 0; i < inst->edges.size(); ++i) {
                Node n{};
                n.original = inst.get();
                n.pin = i;
                n.primary = inst == problem.insts.front();
                nodes.push_back(n);
            }
        }
        for (auto &pin : pins) {
            auto sep = pin->name.find('/');
            auto inst = problem.instNameToPtr.at(pin->name.substr(0,sep));
            auto name = pin->name.substr(sep+1);
            int d = first.at(inst.get()) + inst->findPin(name);
            name[0] = 'Q';
            int q = first.at(inst.get()) + inst->findPin(name);
            nodes[d].endpoint = nodes[q].sourceQ = true;
            nodes[d].mapped = nodes[q].mapped = pin->mapPin.lock();
            nodes[d].logical = nodes[q].logical = pin;
            logicalNodes.emplace(pin.get(),std::make_pair(d,q));
            sinks[nodes[d].mapped->inst.lock().get()].push_back(d);
            drivers[nodes[q].mapped->inst.lock().get()].push_back(q);
        }
        for (auto &inst : problem.insts) {
            if (inst->instType->cellType == Parser::CELL_TYPE::IO) continue;
            int base = first.at(inst.get());
            auto &lib = inst->instType->pins;
            for (size_t i = 0; i < lib.size(); ++i) {
                if (lib[i].pinType != Parser::PIN_TYPE::INPUT && lib[i].pinType != Parser::PIN_TYPE::D) continue;
                for (auto &src : inst->edges[i])
                    connect(first.at(src.inst.get()) + src.pinId, base+i, true);
                if (lib[i].pinType == Parser::PIN_TYPE::INPUT)
                    for (size_t j = 0; j < lib.size(); ++j)
                        if (lib[j].pinType == Parser::PIN_TYPE::OUTPUT) connect(base+i,base+j,false);
            }
        }
        std::vector<int> pending;
        for (size_t i = 0; i < nodes.size(); ++i) {
            pending.push_back(nodes[i].incoming.size());
            if (!pending.back()) order.push_back(i);
        }
        for (size_t i = 0; i < order.size(); ++i) {
            auto &node = nodes[order[i]];
            node.rank = i;
            node.arrival = arrival(order[i],true);
            if (node.endpoint) node.required = node.arrival + node.original->slacks[node.pin];
            for (auto e : node.outgoing) if (--pending[e.pin] == 0) order.push_back(e.pin);
        }
        if (order.size() != nodes.size()) throw std::runtime_error("Combinational cycle in timing graph");
        for (auto i : order) nodes[i].arrival = arrival(i,false);
    }

    double change(const std::shared_ptr<Inst> &bank, const std::shared_ptr<Cell> &type) {
        if (type == bank->getType()) return 0;
        bank->setType(type);
        return updateBank(bank,false);
    }

    // Rank banks by the worst violating endpoint they receive or critically drive.
    // Optional origin targets align a bank pin with its critical wire neighbour.
    using WireTargets = std::map<Inst*,std::vector<Point>>;
    std::map<Inst*,double> criticalBanks(WireTargets *targets = nullptr) const {
        std::map<Inst*,double> scores;
        std::vector<double> severity(nodes.size());
        for (auto it=order.rbegin(); it!=order.rend(); ++it) {
            int i=*it;
            const auto &n=nodes[i];
            if (n.endpoint && std::isfinite(n.arrival))
                severity[i]=std::max(0.0,n.arrival-n.required);
            if (severity[i]<=0) continue;
            if (n.mapped) {
                double &score=scores[n.mapped->inst.lock().get()];
                score=std::max(score,severity[i]);
            }
            for (auto e:n.incoming) {
                const auto &src=nodes[e.pin];
                double a=src.arrival;
                if (e.wire) a+=displacementDelay*n.location(false).distance(src.location(false));
                if (std::abs(a-n.arrival)<1e-8) {
                    severity[e.pin]=std::max(severity[e.pin],severity[i]);
                    if (targets && e.wire) {
                        auto addTarget = [&](const Node &pin, const Node &other) {
                            if (!pin.mapped) return;
                            auto bank = pin.mapped->inst.lock();
                            if (other.mapped && other.mapped->inst.lock() == bank) return;
                            Point offset = pin.location(false) - graph.getLoc(bank->getPos());
                            (*targets)[bank.get()].push_back(other.location(false) - offset);
                        };
                        addTarget(n,src);
                        addTarget(src,n);
                    }
                }
            }
        }
        return scores;
    }

    double totalViolation() const {
        double v=0;
        for (const auto &n:nodes)
            if (n.endpoint && std::isfinite(n.arrival)) v+=std::max(0.0,n.arrival-n.required);
        return v;
    }

    double updateBank(const std::shared_ptr<Inst> &bank, bool changedD) {
        static const std::vector<int> empty;
        return propagate(drivers.at(bank.get()),changedD?sinks.at(bank.get()):empty,changedD);
    }

    // A trial moves just one logical bit; the unselected bit occupying its
    // target slot remains a separate logical graph node in the edge-cost model.
    double assign(const std::shared_ptr<InstPin> &logical,const std::shared_ptr<InstPin> &slot) {
        const auto [d,q]=logicalNodes.at(logical.get());
        nodes[d].mapped=nodes[q].mapped=slot;
        return propagate({q},{d},false);
    }

    void refreshMembership() {
        drivers.clear();
        sinks.clear();
        for (const auto &[pin,indices]:logicalNodes) {
            const auto [d,q]=indices;
            auto bank=nodes[d].mapped->inst.lock().get();
            drivers[bank].push_back(q);
            sinks[bank].push_back(d);
        }
    }

    // Evaluate a single edge with the same forward calculation as assign().
    // Only node arrivals and these two pin mappings survive a drained queue.
    double probe(const std::shared_ptr<InstPin> &logical,const std::shared_ptr<InstPin> &slot) {
        const auto [d,q]=logicalNodes.at(logical.get());
        const auto oldD=nodes[d].mapped,oldQ=nodes[q].mapped;
        const double oldArrival=nodes[q].arrival;
        nodes[d].mapped=nodes[q].mapped=slot;
        changedArrivals.clear();
        const double delta=propagate<true>({q},{d},false);
        for (const auto &[index,value]:changedArrivals) nodes[index].arrival=value;
        nodes[q].arrival=oldArrival;
        nodes[d].mapped=oldD;
        nodes[q].mapped=oldQ;
        return delta;
    }

private:
    template<bool saveChanges=false>
    double propagate(const std::vector<int> &qs,const std::vector<int> &ds,bool refreshMapping) {
        std::priority_queue<int,std::vector<int>,std::greater<int>> queue;
        auto schedule = [&](int i) {
            if (!nodes[i].queued) queue.push(nodes[i].rank);
            nodes[i].queued = true;
        };
        // A changed Q coordinate alters outgoing wires even if Q delay ties.
        for (int q : qs) {
            if (refreshMapping) nodes[q].mapped=nodes[q].logical->mapPin.lock();
            nodes[q].arrival = arrival(q,false);
            for (auto edge : nodes[q].outgoing) schedule(edge.pin);
        }
        for (int d:ds) {
            if (refreshMapping) nodes[d].mapped=nodes[d].logical->mapPin.lock();
            schedule(d);
        }
        double delta = 0;
        while (!queue.empty()) {
            int i = order[queue.top()];
            queue.pop();
            auto &n = nodes[i];
            n.queued = false;
            double next = arrival(i,false);
            if (next == n.arrival) continue;
            if constexpr(saveChanges) changedArrivals.emplace_back(i,n.arrival);
            if (n.endpoint) delta += std::max(0.0,next-n.required) - std::max(0.0,n.arrival-n.required);
            n.arrival = next;
            for (auto e : n.outgoing) schedule(e.pin);
        }
        return delta;
    }
};
