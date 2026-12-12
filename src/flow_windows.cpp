#include "local_timing.h"
#include "assignment.h"
#include <tuple>

void Solution::flowWindows(LocalTiming &timing) {
    using Bank=std::shared_ptr<Inst>;
    using Pin=std::shared_ptr<InstPin>;
    const auto critical=timing.criticalBanks();
    const int radius=2*std::max(binWidth,binHeight);
    int windows=0,proposals=0,accepted=0,crossings=0;
    for (const auto &group:clockGroups) {
        std::vector<Bank> banks,seeds;
        for (const auto &bank:group) {
            if (bank->getNumPins()<2 || bank->getNumPins()>4) continue;
            if (std::any_of(bank->pins.begin(),bank->pins.end(),[](auto &pin){return pin->mapPin.expired();}))
                continue;
            banks.push_back(bank);
            if (critical.count(bank.get())) seeds.push_back(bank);
        }
        std::stable_sort(seeds.begin(),seeds.end(),[&](const Bank &a,const Bank &b){
            return critical.at(a.get())>critical.at(b.get());
        });
        std::set<int> used;
        for (const auto &seed:seeds) {
            if (used.count(seed->uniqueId)) continue;
            std::vector<std::pair<int,int>> near;
            Point origin=graph.getLoc(seed->getPos());
            for (int i=0;i<int(banks.size());++i) {
                const auto &b=banks[i];
                if (b==seed || used.count(b->uniqueId)) continue;
                int dist=origin.distance(graph.getLoc(b->getPos()));
                if (dist<=radius) near.emplace_back(dist,i);
            }
            if (near.empty()) continue;
            const size_t k=std::min<size_t>(2,near.size());
            std::partial_sort(near.begin(),near.begin()+k,near.end());
            std::vector<Bank> window={seed};
            for (size_t i=0;i<k;++i) window.push_back(banks[near[i].second]);
            ++windows;
            std::vector<Pin> slots,bits;
            for (const auto &bank:window) {
                used.insert(bank->uniqueId);
                for (const auto &slot:bank->pins) {
                    slots.push_back(slot);
                    bits.push_back(slot->mapPin.lock());
                }
            }
            int n=bits.size();
            std::vector<std::vector<double>> costs(n,std::vector<double>(n));
            for (int i=0;i<n;++i) for (int j=0;j<n;++j) {
                if (i==j) continue;
                costs[i][j]=timing.probe(bits[i],slots[j]);
#ifdef MBFF_VERIFY_PROBE
                const double reference=timing.assign(bits[i],slots[j]);
                timing.assign(bits[i],slots[i]);
                if (reference!=costs[i][j]) throw std::runtime_error("single-edge cost mismatch");
#endif
            }
            auto choice=minimumCostAssignment(costs);
            int crosses=0;
            for (int i=0;i<n;++i) crosses+=slots[i]->inst.lock()!=slots[choice[i]]->inst.lock();
            if (!crosses) continue;
            ++proposals;
            double delta=0;
            for (int i=0;i<n;++i) if (choice[i]!=i)
                delta+=timing.assign(bits[i],slots[choice[i]]);
            if (delta < -1e-8) {
                ++accepted;
                crossings+=crosses;
                for (int i=0;i<n;++i) {
                    slots[choice[i]]->mapPin=bits[i];
                    bits[i]->mapPin=slots[choice[i]];
                }
            } else {
                for (int i=0;i<n;++i) if (choice[i]!=i) timing.assign(bits[i],slots[i]);
            }
        }
    }
    timing.refreshMembership();
    std::cout<<"flow windows "<<windows<<" proposed "<<proposals<<" accepted "<<accepted
             <<" cross_bits "<<crossings<<"\n";
}
