#include "local_timing.h"
#include <chrono>
#include <iomanip>
#include <numeric>
#include <fstream>

namespace {
using Bank = std::shared_ptr<Inst>;

class Density {
    Parser::Problem &p;
    int nx, ny;
    std::vector<long long> used;
    std::vector<double> limit;
public:
    int violations = 0;
    explicit Density(Parser::Problem &problem) : p(problem) {
        nx=(p.dieEx-p.dieSx+binWidth-1)/binWidth;
        ny=(p.dieEy-p.dieSy+binHeight-1)/binHeight;
        used.resize(nx*ny);
        for (int y=0;y<ny;++y) for (int x=0;x<nx;++x) {
            int w=std::min(binWidth,p.dieEx-p.dieSx-x*binWidth);
            int h=std::min(binHeight,p.dieEy-p.dieSy-y*binHeight);
            limit.push_back(double(w)*h*binMaxUtil/100);
        }
        for (auto &inst:p.insts) {
            auto cell=inst->instType;
            if (cell->cellType==Parser::CELL_TYPE::GATE)
                add(inst->pos,cell->width,cell->height,1);
        }
    }
    void add(Point loc,int w,int h,int sign) {
        int x0=std::max(0,loc.x-p.dieSx), y0=std::max(0,loc.y-p.dieSy);
        int x1=std::min(p.dieEx,loc.x+w)-p.dieSx, y1=std::min(p.dieEy,loc.y+h)-p.dieSy;
        for (int y=y0/binHeight;y*binHeight<y1;++y) {
            for (int x=x0/binWidth;x*binWidth<x1;++x) {
                int id=y*nx+x;
                violations-=used[id]>limit[id];
                long long dx=std::min(x1,(x+1)*binWidth)-std::max(x0,x*binWidth);
                int dy=std::min(y1,(y+1)*binHeight)-std::max(y0,y*binHeight);
                used[id]+=sign*dx*dy;
                violations+=used[id]>limit[id];
            }
        }
    }
    void bank(const Bank &inst,Point site,int sign) {
        auto cell=inst->getType();
        add(graph.getLoc(site),cell->oriWidth,cell->oriHeight,sign);
    }
};

std::vector<Bank> rankedMovers(const std::vector<std::set<Bank, SharedInstComparator>> &clockGroups,
                               const std::map<Inst*,double> &critical, Density &bins) {
    std::vector<Bank> ranked;
    for (const auto &group:clockGroups) for (const auto &bank:group) {
        bins.bank(bank,bank->getPos(),1);
        if (bank->getNumPins()>1 && critical.count(bank.get())) ranked.push_back(bank);
    }
    std::stable_sort(ranked.begin(),ranked.end(),[&](const Bank &a,const Bank &b){
        return critical.at(a.get())>critical.at(b.get());
    });
    // Limit search to the worst tenth of critical MBFFs in one pass.
    ranked.resize((ranked.size()+9)/10);
    return ranked;
}

}

void Solution::reorderBits(LocalTiming &timing) {
    auto critical=timing.criticalBanks();
    int tested=0,accepted=0;
    for (const auto &group:clockGroups) for (const auto &bank:group) {
        int n=bank->getNumPins();
        if ((n!=2 && n!=4) || !critical.count(bank.get())) continue;
        std::vector<std::shared_ptr<InstPin>> original;
        for (const auto &pin:bank->pins) original.push_back(pin->mapPin.lock());
        if (std::any_of(original.begin(),original.end(),[](const auto &pin){return !pin;})) continue;
        std::vector<int> order(n);
        std::iota(order.begin(),order.end(),0);
        auto best=order;
        auto apply=[&](const std::vector<int> &perm) {
            for (int i=0;i<n;++i) {
                bank->pins[i]->mapPin=original[perm[i]];
                original[perm[i]]->mapPin=bank->pins[i];
            }
            return timing.updateBank(bank,true);
        };
        double delta=0, bestDelta=0;
        while (std::next_permutation(order.begin(),order.end())) {
            ++tested;
            delta+=apply(order);
            if (delta<bestDelta-1e-8) { bestDelta=delta; best=order; }
        }
        apply(best);
        if (bestDelta<0) ++accepted;
    }
    std::cout<<"pins tested "<<tested<<" accepted "<<accepted<<"\n";
}

void Solution::moveCritical(Parser::Problem &problem,LocalTiming &timing,bool useWireTargets) {
    Density bins(problem);
    LocalTiming::WireTargets targets;
    auto critical=timing.criticalBanks(useWireTargets ? &targets : nullptr);
    auto ranked = rankedMovers(clockGroups,critical,bins);
    int tested=0,accepted=0, before=bins.violations;
    for (const auto &bank:ranked) {
        Point origin=bank->getPos(), best=origin;
        const int baseBins=bins.violations;
        bins.bank(bank,origin,-1);
        place(bank,origin,-1);
        double bestCost=0,delta=0;
        auto trySite = [&](Point pos) {
            if (pos == origin || !canPlace(bank,pos)) return;
            ++tested;
            bank->setPos(pos);
            delta+=timing.updateBank(bank,true);
            bins.bank(bank,pos,1);
            double cost=alpha*delta+lambda*(bins.violations-baseBins);
            bins.bank(bank,pos,-1);
            if (cost<bestCost-1e-8) {bestCost=cost; best=pos;}
        };
        if (useWireTargets) {
            const auto &points = targets[bank.get()];
            if (!points.empty()) {
                auto median = [&](int Point::*axis) {
                    std::vector<int> coordinates;
                    for (Point p : points) coordinates.push_back(p.*axis);
                    auto middle = coordinates.begin() + coordinates.size()/2;
                    std::nth_element(coordinates.begin(), middle, coordinates.end());
                    return *middle;
                };
                Point center = graph.getSiteLoc(Point(median(&Point::x), median(&Point::y)));
                center.x = std::clamp(center.x, 0, graph.xCount-bank->getSize().x);
                center.y = std::clamp(center.y, 0, graph.yCount-bank->getSize().y);
                // Probe the median and a short step toward it even when the median is occupied.
                Point step(std::clamp(center.x-origin.x,-1,1),std::clamp(center.y-origin.y,-1,1));
                trySite(center);
                if (origin+step != center) trySite(origin+step);
            }
        } else {
            for (int dy=-1;dy<=1;++dy) for (int dx=-2;dx<=2;++dx)
                trySite(origin+Point(dx,dy));
        }
        place(bank,best,1);
        timing.updateBank(bank,true);
        bins.bank(bank,best,1);
        if (best!=origin) ++accepted;
    }
    std::cout<<"move ranked "<<ranked.size()<<" tested "<<tested<<" accepted "<<accepted
             <<" bins "<<before<<" "<<bins.violations<<"\n";
}

void Solution::slideNeighbors(Parser::Problem &problem,LocalTiming &timing) {
    struct Slide {
        Bank inst;
        Point oldSite,newSite;
    };
    using Plan=std::vector<Slide>;
    Density bins(problem);
    auto critical=timing.criticalBanks();
    auto ranked = rankedMovers(clockGroups,critical,bins);
    // The nearest blocker moves the minimum distance that clears its predecessor.
    // Scan the swept leading edge, including every row occupied by a tall cell.
    auto makePlan=[&](Bank inst,int shift) {
        Plan plan;
        const int direction=shift>0?1:-1;
        while (true) {
            Point old=inst->getPos(),size=inst->getSize();
            Point target=old+Point(shift,0);
            if (target.x<0 || target.x+size.x>graph.xCount) return Plan{};
            plan.push_back({inst,old,target});
            Bank next;
            for (int step=1;step<=std::abs(shift) && !next;++step) {
                int x=direction>0 ? old.x+size.x-1+step : old.x-step;
                for (int y=old.y;y<old.y+size.y;++y) {
                    if (!isOccupied(Point(x,y))) continue;
                    next=instMap[x][y];
                    if (!next || next->getPos().y!=old.y || next->getSize().y!=size.y ||
                        next->getType()->oriHeight!=inst->getType()->oriHeight || plan.size()>=3)
                        return Plan{};
                    break;
                }
            }
            if (!next) return plan;
            shift=direction>0 ? target.x+size.x-next->getPos().x :
                                target.x-(next->getPos().x+next->getSize().x);
            inst=next;
        }
    };
    auto simulate=[&](const Plan &plan,bool forward) {
        double delta=0;
        for (const auto &s:plan) {
            Point pos=forward?s.newSite:s.oldSite;
            bins.bank(s.inst,s.inst->getPos(),-1);
            s.inst->setPos(pos);
            bins.bank(s.inst,pos,1);
            delta+=timing.updateBank(s.inst,true);
        }
        return delta;
    };
    int tries=0,accepted=0,participants=0,before=bins.violations;
    for (const auto &seed:ranked) {
        Plan best;
        double bestCost=0;
        for (int shift:{-1,1,-2,2,-4,4}) {
            Plan plan=makePlan(seed,shift);
            if (plan.size()<2) continue;  // Only evaluate genuine cooperative moves.
            ++tries;
            int prior=bins.violations;
            double delta=simulate(plan,true);
            double cost=alpha*delta+lambda*(bins.violations-prior);
            simulate(plan,false);
            if (cost<bestCost-1e-8) {bestCost=cost;best=plan;}
        }
        if (best.empty()) continue;
        for (const auto &s:best) place(s.inst,s.oldSite,-1);
        simulate(best,true);
        for (const auto &s:best) place(s.inst,s.newSite,1);
        ++accepted;
        participants+=best.size();
    }
    std::cout<<"row ranked "<<ranked.size()<<" tested "<<tries<<" accepted "<<accepted
             <<" participants "<<participants<<" bins "<<before<<" "<<bins.violations<<"\n";
}

// For the same slot assignment, equal D offsets preserve the incoming wires.
// A Q delay advantage must cover even the worst extra outgoing wire length.
static bool dominatesJointModel(const Cell &a, const Cell &b, bool earlier) {
    if (alpha < 0 || beta < 0 || displacementDelay < 0 || a.power > b.power) return false;
    for (size_t i = 0; i < a.pins.size(); ++i) {
        const auto &pa = a.pins[i];
        const auto &pb = b.pins[i];
        if (pa.dPinLocation != pb.dPinLocation) return false;
        Point q = pa.qPinLocation;
        if (a.qQinDelay + displacementDelay * q.distance(pb.qPinLocation) > b.qQinDelay)
            return false;
    }
    // Keep the earlier model when a timing improvement can leave slack unchanged.
    return earlier || beta * (b.power - a.power) > 1e-8;
}

void Solution::refineJoint(LocalTiming &timing) {
    const auto critical = timing.criticalBanks();
    using Shape = std::tuple<int,int,int>;
    std::map<Shape,std::vector<std::shared_ptr<Cell>>> library;
    for (const auto &cell : cells)
        library[{cell->oriWidth, cell->oriHeight, int(cell->pins.size())}].push_back(cell);

    int prunedModels = 0;
    std::map<Shape,int> removedByShape;
    for (auto &[shape, models] : library) {
        const int bits = std::get<2>(shape);
        if (bits != 2 && bits != 4) continue;
        if (models.size() < 2) {
            models.clear(); // Joint search requires at least two models of this shape before pruning.
            continue;
        }
        std::vector<std::shared_ptr<Cell>> kept;
        for (size_t i = 0; i < models.size(); ++i) {
            bool dominated = false;
            for (size_t j = 0; j < models.size(); ++j) {
                if (i != j && dominatesJointModel(*models[j], *models[i], j < i)) {
                    dominated = true;
                    break;
                }
            }
            if (dominated) ++prunedModels;
            else kept.push_back(models[i]);
        }
        removedByShape[shape] = models.size() - kept.size();
        models.swap(kept);
    }
    int searched = 0, trials = 0, accepted = 0, changedType = 0, changedOrder = 0;
    long long skippedTrials = 0;
    for (const auto &group : clockGroups) for (const auto &bank : group) {
        const auto initial = bank->getType();
        const int n = bank->getNumPins();
        if ((n != 2 && n != 4) || !critical.count(bank.get())) continue;
        const auto &models = library.at({initial->oriWidth, initial->oriHeight, n});
        if (models.empty()) continue;
        std::vector<std::shared_ptr<InstPin>> logical;
        for (const auto &slot : bank->pins) logical.push_back(slot->mapPin.lock());
        if (std::find(logical.begin(), logical.end(), nullptr) != logical.end()) continue;
        ++searched;
        skippedTrials += (n == 2 ? 2 : 24) * removedByShape.at({initial->oriWidth,initial->oriHeight,n});
        std::vector<int> identity(n);
        std::iota(identity.begin(), identity.end(), 0);
        auto bestType = initial;
        auto bestOrder = identity;
        auto apply = [&](const std::shared_ptr<Cell> &type, const std::vector<int> &order) {
            bank->setType(type);
            for (int i = 0; i < n; ++i) {
                bank->pins[i]->mapPin = logical[order[i]];
                logical[order[i]]->mapPin = bank->pins[i];
            }
            return timing.updateBank(bank, true);
        };
        double deltaTns = 0, bestCost = 0;
        for (const auto &type : models) {
            auto order = identity;
            do {
                ++trials;
                deltaTns += apply(type, order);
                const double cost = alpha*deltaTns + beta*(type->power-initial->power);
                if (cost < bestCost-1e-8) {
                    bestCost = cost;
                    bestType = type;
                    bestOrder = order;
                }
            } while (std::next_permutation(order.begin(),order.end()));
        }
        apply(bestType,bestOrder);
        if (bestCost < 0) ++accepted;
        changedType += bestType != initial;
        changedOrder += bestOrder != identity;
    }
    std::cout << "joint banks " << searched << " trials " << trials << " accepted " << accepted
              << " pruned_models " << prunedModels << " skipped_trials " << skippedTrials
              << " type " << changedType << " order " << changedOrder << "\n";
}

void Solution::recombine(Parser::Problem &problem,LocalTiming &timing,const std::string &donorLayout) {
    // A component links both alternative homes of every logical bit, and
    // every old/new pair competing for any physical placement site.
    std::vector<Bank> banks;
    std::map<Inst*,int> oldId;
    std::map<std::string,std::shared_ptr<InstPin>> logical;
    for (const auto &group:clockGroups) for (const auto &bank:group) {
        oldId.emplace(bank.get(),banks.size());
        banks.push_back(bank);
        for (const auto &slot:bank->pins) {
            auto bit=slot->mapPin.lock();
            logical.emplace(bit->name,bit);
        }
    }
    const int oldCount=banks.size();
    std::map<std::string,std::shared_ptr<Cell>> library;
    for (const auto &cell:cells) library.emplace(cell->name,cell);
    std::ifstream input(donorLayout);
    std::string tag,name,model;
    int count=0;
    if (!(input>>tag>>count) || tag!="CellInst" || count<=0) throw std::runtime_error("bad donor header");
    std::vector<int> parent(oldCount+count);
    std::iota(parent.begin(),parent.end(),0);
    auto root=[&](int i) {
        while (i!=parent[i]) { parent[i]=parent[parent[i]]; i=parent[i]; }
        return i;
    };
    auto link=[&](int i,int j) { parent[root(i)]=root(j); };
    std::map<std::string,int> donorId;
    for (int j=0;j<count;++j) {
        Point loc;
        if (!(input>>tag>>name>>model>>loc.x>>loc.y) || tag!="Inst") throw std::runtime_error("bad donor instance");
        Point site=graph.getSiteLoc(loc);
        auto bank=std::make_shared<Inst>(library.at(model),site);
        bank->setGroupId(-1);
        for (int i=0;i<bank->getNumPins();++i) bank->pins.push_back(std::make_shared<InstPin>(bank,i));
        const int id=banks.size();
        if (!donorId.emplace(name,id).second) throw std::runtime_error("duplicate donor name");
        banks.push_back(bank);
        Point end=site+bank->getSize();
        if (graph.getLoc(site)!=loc || site.x<0 || site.y<0 || end.x>graph.xCount || end.y>graph.yCount)
            throw std::runtime_error("illegal donor site");
        for (int x=site.x;x<end.x;++x) for (int y=site.y;y<end.y;++y) {
            const auto &old=instMap[x][y];
            if (old) link(oldId.at(old.get()),id);
        }
    }
    std::string src,dst;
    std::set<std::string> mapped;
    while (input>>src>>tag>>dst) {
        auto bit=logical.find(src);
        if (bit==logical.end()) continue;  // Only D-pin records identify logical bits.
        const auto split=dst.rfind('/');
        if (tag!="map" || split==std::string::npos || dst.at(split+1)!='D' || !mapped.insert(src).second)
            throw std::runtime_error("bad donor mapping");
        int id=donorId.at(dst.substr(0,split));
        auto &bank=banks[id];
        int pin=dst.size()==split+2 ? 0 : std::stoi(dst.substr(split+2));
        auto &slot=bank->pins.at(pin);
        if (!slot->mapPin.expired()) throw std::runtime_error("duplicate donor pin");
        slot->mapPin=bit->second;
        auto old=bit->second->mapPin.lock()->inst.lock();
        if (bank->getGroupId()!=-1 && bank->getGroupId()!=old->getGroupId()) throw std::runtime_error("clock conflict");
        bank->setGroupId(old->getGroupId());
        link(oldId.at(old.get()),id);
    }
    if (mapped.size()!=logical.size()) throw std::runtime_error("missing donor bits");
    struct Component {std::vector<Bank> oldBanks,newBanks;};
    std::map<int,Component> parts;
    Density bins(problem);
    for (int id=0;id<int(banks.size());++id) {
        auto &part=parts[root(id)];
        if (id<oldCount) {
            part.oldBanks.push_back(banks[id]);
            bins.bank(banks[id],banks[id]->getPos(),1);
        } else part.newBanks.push_back(banks[id]);
    }
    auto fixedCost=[](const Bank &bank) {
        const auto cell=bank->getType();
        return beta*cell->power+Gamma*double(cell->oriWidth)*cell->oriHeight;
    };
    int accepted=0;
    for (auto &[id,part]:parts) {
        const int before=bins.violations;
        double cost=0,deltaTns=0;
        for (const auto &bank:part.oldBanks) {
            cost-=fixedCost(bank);
            bins.bank(bank,bank->getPos(),-1);
        }
        for (const auto &bank:part.newBanks) {
            cost+=fixedCost(bank);
            bins.bank(bank,bank->getPos(),1);
            for (const auto &slot:bank->pins) {
                auto bit=slot->mapPin.lock();
                if (!bit) throw std::runtime_error("empty donor slot");
                deltaTns+=timing.assign(bit,slot);
            }
        }
        cost+=alpha*deltaTns+lambda*(bins.violations-before);
        if (cost < -1e-6) {
            for (const auto &old:part.oldBanks) {
                place(old,old->getPos(),-1);
                clockGroups.at(old->getGroupId()).erase(old);
            }
            for (const auto &bank:part.newBanks) {
                place(bank,bank->getPos(),1);
                clockGroups.at(bank->getGroupId()).insert(bank);
                for (const auto &slot:bank->pins) slot->mapPin.lock()->mapPin=slot;
            }
            ++accepted;
        } else {
            for (const auto &bank:part.newBanks) bins.bank(bank,bank->getPos(),-1);
            for (const auto &old:part.oldBanks) {
                bins.bank(old,old->getPos(),1);
                for (const auto &slot:old->pins) deltaTns+=timing.assign(slot->mapPin.lock(),slot);
            }
        }
    }
    timing.refreshMembership();
    std::cout<<"crossover components "<<parts.size()<<" accepted "<<accepted<<"\n";
}

void Solution::refineTns(Parser::Problem &problem,const std::string &mode) {
    using Clock=std::chrono::steady_clock;
    auto start=Clock::now();
    LocalTiming timing(problem,initInstPins);
    auto stage=[&](const char *name) {
        auto end=Clock::now();
        std::cout<<std::setprecision(14)<<"stage "<<name<<" "<<std::chrono::duration<double>(end-start).count()
                 <<" tns "<<timing.totalViolation()<<"\n";
        start=Clock::now();
    };
    stage("graph");
    refineSameSize(timing); stage("size");
    reorderBits(timing); stage("pins");
    moveCritical(problem,timing); stage("move");
    if (mode=="combined" || mode=="flow") { flowWindows(timing); stage("flow"); }
    if (mode=="combined" || mode=="row") { slideNeighbors(problem,timing); stage("row"); }
    if (mode=="combined") { refineJoint(timing); stage("joint"); }
    for (size_t i = 0; i < donorLayouts.size(); ++i) {
        recombine(problem,timing,donorLayouts[i]); stage("blend");
        if (i == 0) {
            moveCritical(problem,timing,true); stage("wire-median");
        }
    }
    Density density(problem);
    double power=0, area=0;
    for (const auto &group:clockGroups) for (const auto &bank:group) {
        density.bank(bank,bank->getPos(),1);
        power+=bank->getType()->power;
        area+=double(bank->getType()->oriWidth)*bank->getType()->oriHeight;
    }
    std::cout<<std::setprecision(17)<<"construction cost "
             <<alpha*timing.totalViolation()+beta*power+Gamma*area+lambda*density.violations<<"\n";
}
