#ifndef ALGORITHM_H
#define ALGORITHM_H

#include "parser.h"
#include <climits>
#include <queue>
#include <optional>
#include <set>
#include <vector>

using Parser::Point;
struct Graph {
    Point getLoc(Point pos);
    Point getSiteLoc(Point pos);
    int siteWidth, siteHeight, xCount, yCount;
    Point lowerLeftLoc;
};

extern int gInstIndex, gInstPinIndex;
extern Graph graph;
extern double displacementDelay, binMaxUtil, alpha, beta, Gamma, lambda;
extern int maxBankingLen, binWidth, binHeight;
extern bool needTns, needRelocate;

struct DQPin {
    Point dPinLocation, qPinLocation;
};

struct Cell {
    int width, height;
    int oriWidth, oriHeight;
    std::vector<DQPin> pins;
    double qQinDelay, power, area, scorePerBit;
    std::string name;
};

class InstPin;
class Inst;
class Solution;
class LocalTiming;

struct SharedInstComparator {
    bool operator()(const std::shared_ptr<Inst> &lhs,
                    const std::shared_ptr<Inst> &rhs) const;
};

struct WeakInstPinComparator {
    bool operator()(const std::weak_ptr<InstPin> &lhs,
                    const std::weak_ptr<InstPin> &rhs) const;
};

class InstPin {
public:
    InstPin() { id = gInstPinIndex++; }
    InstPin(std::shared_ptr<Inst> _inst, int8_t _pinId)
        : InstPin(_inst, _pinId, gInstPinIndex++) {}
    InstPin(std::shared_ptr<Inst> owner, int8_t index, int reservedId)
        : inst(owner), pinId(index), id(reservedId) {}
    std::weak_ptr<Inst> inst;
    int8_t pinId;
    int id;
    std::string name;
    std::weak_ptr<InstPin> mapPin;

    std::set<std::weak_ptr<InstPin>, WeakInstPinComparator>
        affectPins;

    double initSlack = 0;
    Point getDPinLocation();
    Point getQPinLocation();
    double distance(std::shared_ptr<InstPin> other);
};

class Inst {
public:
    Inst() { uniqueId = gInstIndex++; }
    Inst(std::shared_ptr<Cell> cell) {
        setType(cell);
        uniqueId = gInstIndex++;
    }
    Inst(std::shared_ptr<Cell> cell, Point pos) : Inst(cell, pos, gInstIndex++) {}
    Inst(std::shared_ptr<Cell> cell, Point pos, int reservedId) {
        setType(cell);
        setPos(pos);
        uniqueId = reservedId;
    }

    std::shared_ptr<Cell> getType() const { return type_; }
    Point getPos() const { return pos_; }
    int getNumPins() const { return type_->pins.size(); }
    Point getSize() const { return Point(type_->width, type_->height); }
    int getGroupId() const { return groupId; }
    void setGroupId(int id) { groupId = id; }
    void setType(std::shared_ptr<Cell> type);
    void setPos(Point pos) { pos_ = pos; }
    void setName(std::string name) { this->name = name; }
    std::string getName() const { return name; }
    int getDis2BankedFF() const { return dis2bankedFF; }
    void setDis2BankedFF(int dis) { dis2bankedFF = dis; }
    Point getCenterPos() {
        return pos_ + Point(type_->width / 2, type_->height / 2);
    }
    std::set<std::shared_ptr<Inst>, SharedInstComparator> potential;
    int usedPinCnts = 0;
    int totalCritcal;
    double initNegativeSlack;
    int uniqueId;
    int totalEstimateCriticalPathCnt = 0;
    std::vector<std::shared_ptr<InstPin>> pins;
private:
    std::shared_ptr<Cell> type_;
    std::string name;
    Point pos_;
    int groupId, dis2bankedFF;
};

// A batch contains one cell type. Earlier batches have already committed
// every full bank to the permanent placement map.
struct CandidateBatch {
    struct Site {
        Point pos;
        std::shared_ptr<Inst> inst;
    };
    explicit CandidateBatch(std::shared_ptr<Cell> type)
        : cell(type), firstInst(gInstIndex), firstPin(gInstPinIndex),
          owner(size_t(graph.xCount) * graph.yCount, -1) {}
    int &at(int x, int y) { return owner[size_t(x) * graph.yCount + y]; }
    std::shared_ptr<Cell> cell;
    int firstInst, firstPin;
    std::vector<int> owner;
    std::vector<Site> sites;
    std::vector<std::shared_ptr<Inst>> active;
};

class Solution {
public:
    enum class Construction { Standard, Mirror, NetAnchor, FullPacks, PhysicalDistance, PerBit };
    Construction construction = Construction::Standard;
    std::vector<std::string> donorLayouts;
    void recombine(Parser::Problem &problem, LocalTiming &timing, const std::string &donorLayout);
    void initFromProblem(Parser::Problem &problem);
    void output(std::string outputFileDir);

    int getInstsDistance(std::shared_ptr<Inst> inst1,
                         std::shared_ptr<Inst> inst2);
    int getInst2PointDistanceByCenter(std::shared_ptr<Inst> inst1, Point pos);

    std::shared_ptr<Cell> cells1b, cells2b, cells4b;
    std::vector<std::shared_ptr<Cell>> replaceCells1b, replaceCells2b,
        replaceCells4b;
    void getSortedCells();
    int calcInstBankWeight(std::shared_ptr<Inst> inst1,
                           std::shared_ptr<Inst> inst2);

    void tessellation(CandidateBatch &batch);
    void run();
    void refineTns(Parser::Problem &problem, const std::string &mode);
    void refineSameSize(class LocalTiming &timing);
    void reorderBits(LocalTiming &timing);
    void refineJoint(LocalTiming &timing);
    void moveCritical(Parser::Problem &problem, LocalTiming &timing, bool useWireTargets = false);
    void flowWindows(LocalTiming &timing);
    void slideNeighbors(Parser::Problem &problem,LocalTiming &timing);
    void matchingFast(std::vector<std::shared_ptr<Inst>> &, int, int, int, CandidateBatch &);
    void purify(std::vector<std::shared_ptr<Inst>> &tessellationInsts);
    void removeNoPotentialInsts(
        std::vector<std::shared_ptr<Inst>> &tessellationInsts);
    void isolateRelocate(std::vector<std::shared_ptr<Inst>> &isolate,
                         std::vector<std::shared_ptr<Inst>> &tessellationInsts);
    void generateSolution(
        std::vector<std::shared_ptr<Inst>> &tessellationInsts);
    void mergingUnfull(std::vector<std::shared_ptr<Inst>> &tessellationInsts);
    void mergingGroup(std::vector<std::shared_ptr<Inst>> &tesselGroup);
    Point getInstCenter(std::shared_ptr<Inst> inst);
    int relocateGroup(
        std::set<std::shared_ptr<Inst>, SharedInstComparator> &group);
    int getDis2BankedFF(std::shared_ptr<Inst> inst);


    void swap(std::set<std::shared_ptr<Inst>, SharedInstComparator> &group);

    void initCalculateSlack();

    const int numThreads = 8;


private:
    std::vector<std::shared_ptr<Inst>> bitBidders() const;
    std::map<int, std::vector<Point>> netAnchors;
    void claimFullPacks(const std::vector<std::shared_ptr<Inst>> &insts,
                        const std::vector<std::vector<int>> &candidates, CandidateBatch &batch);
    bool canPlace(std::shared_ptr<const Inst> inst, Point pos) const;
    bool canPlace(std::shared_ptr<const Cell> cell, Point pos) const;
    bool isOccupied(Point pos) const;
    void place(std::shared_ptr<Inst> inst, Point pos, int type = 1);
    std::optional<Point> nearestLegalOrigin(const std::shared_ptr<Cell> &cell, Point origin) const;

    std::vector<std::shared_ptr<Cell>> cells;
    std::vector<std::set<std::shared_ptr<Inst>, SharedInstComparator>>
        clockGroups;
    std::vector<std::shared_ptr<Inst>> initInsts;
    std::vector<std::shared_ptr<InstPin>> initInstPins;

    std::vector<std::vector<int>> suffixMap;
    std::vector<std::vector<std::shared_ptr<Inst>>> instMap;
};

#endif
