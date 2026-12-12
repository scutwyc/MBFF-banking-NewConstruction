#include "algorithm.h"
#include <algorithm>
#include <fstream>
#include <limits>

#include <chrono>
#include <cmath>
#include <iostream>
#include <thread>

bool SharedInstComparator::operator()(const std::shared_ptr<Inst>& lhs, const std::shared_ptr<Inst>& rhs) const {
    return lhs->uniqueId < rhs->uniqueId;
}

bool WeakInstPinComparator::operator()(const std::weak_ptr<InstPin>& lhs, const std::weak_ptr<InstPin>& rhs) const {
    return lhs.lock()->id < rhs.lock()->id;
}

int gInstIndex = 0;
int gInstPinIndex = 0;
Graph graph;
double displacementDelay, binMaxUtil, alpha, beta, Gamma, lambda;
int maxBankingLen, binWidth, binHeight;
bool needTns, needRelocate;

int Solution::getInstsDistance(std::shared_ptr<Inst> inst1, std::shared_ptr<Inst> inst2) {
    int dx = std::abs(graph.getLoc(inst1->getPos()).x - graph.getLoc(inst2->getPos()).x);
    int dy = std::abs(graph.getLoc(inst1->getPos()).y - graph.getLoc(inst2->getPos()).y);
    return dx + dy;
}

Point InstPin::getDPinLocation() {
    auto instPtr = inst.lock();
    return graph.getLoc(instPtr->getPos()) + instPtr->getType()->pins[pinId].dPinLocation;
}

Point InstPin::getQPinLocation() {
    auto instPtr = inst.lock();
    return graph.getLoc(instPtr->getPos()) + instPtr->getType()->pins[pinId].qPinLocation;
}

Point Graph::getLoc(Point pos) {
    return Point(pos.x * siteWidth, pos.y * siteHeight) + lowerLeftLoc;
}
Point Graph::getSiteLoc(Point pos) {
    if (siteWidth == 0 || siteHeight == 0) {
        std::cerr << "Error: site dimension is zero" << std::endl;
        exit(1);
    }
    return Point((pos.x - lowerLeftLoc.x) / siteWidth,
                 (pos.y - lowerLeftLoc.y) / siteHeight);
}
void Inst::setType(std::shared_ptr<Cell> type) {
    type_ = type;
}

bool Solution::canPlace(std::shared_ptr<const Inst> inst, Point pos) const {
    Point pos2 = pos + inst->getSize();
    if (pos.x < 0 || pos2.x > graph.xCount || pos.y < 0 || pos2.y > graph.yCount) {
        return false;
    }
    for (int y = pos.y; y < pos2.y; y++) {
        if (suffixMap[y][pos.x] - suffixMap[y][pos2.x] > 0) {
            return false;
        }
    }
    return true;
}

bool Solution::canPlace(std::shared_ptr<const Cell> cell, Point pos) const {
    Point pos2 = pos + Point(cell->width, cell->height);
    if (pos.x < 0 || pos2.x > graph.xCount || pos.y < 0 || pos2.y > graph.yCount) {
        return false;
    }
    for (int y = pos.y; y < pos2.y; y++) {
        if (suffixMap[y][pos.x] > suffixMap[y][pos2.x]) {
            return false;
        }
    }
    return true;
}

bool Solution::isOccupied(Point pos) const {
    if (pos.x < 0 || pos.x >= graph.xCount || pos.y < 0 || pos.y >= graph.yCount) {
        return true;
    }
    return suffixMap[pos.y][pos.x] > suffixMap[pos.y][pos.x + 1];
}

void Solution::place(std::shared_ptr<Inst> inst, Point pos, int type) {
    if (type == 1 && !canPlace(inst, pos)) {
        std::cerr << "Error: overlap at (" << pos.x << ", " << pos.y << ")" << std::endl;
        exit(1);
    }

    inst->setPos(pos);
    Point pos2 = pos + inst->getSize();
    for (int y = pos.y; y < pos2.y; y++) {
        for (int x = 0; x < pos2.x; x++) {
            suffixMap[y][x] += type * (pos2.x - std::max(x, pos.x));
        }
    }

    if (type == 1) {
        for (int x = pos.x; x < pos2.x; x++) {
            for (int y = pos.y; y < pos2.y; y++) {
                instMap[x][y] = inst;
            }
        }
    }
    if (type == -1) {
        for (int x = pos.x; x < pos2.x; x++) {
            for (int y = pos.y; y < pos2.y; y++) {
                instMap[x][y] = nullptr;
            }
        }
    }
}

void Solution::initFromProblem(Parser::Problem& problem) {
    binWidth = problem.binWidth;
    binHeight = problem.binHeight;
    displacementDelay = problem.displacementDelay;
    binMaxUtil = problem.binMaxUtil;
    alpha = problem.alpha;
    beta = problem.beta;
    Gamma = problem.Gamma;
    lambda = problem.lambda;
    graph.lowerLeftLoc = problem.gridGraph.lowerLeft;
    graph.siteWidth = problem.gridGraph.xLen;
    graph.siteHeight = problem.gridGraph.yLen;
    graph.xCount = problem.gridGraph.numX;
    graph.yCount = problem.gridGraph.numY;
    needTns = problem.needTns;
    needRelocate = problem.needRelocate;

    std::map<std::shared_ptr<Parser::Cell>, std::shared_ptr<Cell>> oldToNewCell;
    std::map<std::shared_ptr<Parser::Inst>, std::shared_ptr<Inst>> oldToNewInst;

    for (auto& oldCell : problem.cells) {
        if (oldCell->cellType != Parser::CELL_TYPE::FLIPFLOP) {
            continue;
        }
        auto newCell = std::make_shared<Cell>();
        newCell->oriWidth = oldCell->width;
        newCell->oriHeight = oldCell->height;
        newCell->name = oldCell->name;
        newCell->qQinDelay = oldCell->qPinDelay;
        newCell->power = oldCell->power;
        newCell->pins.resize(oldCell->numBits);
        for (auto& oldPin : oldCell->pins) {
            if (oldPin.pinType == Parser::PIN_TYPE::CLK) {
                continue;
            }
            int pinId = oldCell->numBits == 1 ? 0 : std::stoi(oldPin.name.substr(1));
            if (oldPin.pinType == Parser::PIN_TYPE::D) {
                newCell->pins[pinId].dPinLocation = oldPin.pos;
            } else if (oldPin.pinType == Parser::PIN_TYPE::Q) {
                newCell->pins[pinId].qPinLocation = oldPin.pos;
            }
        }
        oldToNewCell[oldCell] = newCell;
        cells.emplace_back(newCell);
    }

    for (auto& oldInst : problem.insts) {
        if (oldInst->instType->cellType != Parser::CELL_TYPE::FLIPFLOP) {
            continue;
        }
        int numBits = oldInst->instType->numBits;
        auto newInst = std::make_shared<Inst>();

        Point pos = oldInst->pos;
        newInst->setPos(graph.getSiteLoc(pos));
        newInst->setType(oldToNewCell[oldInst->instType]);
        newInst->totalEstimateCriticalPathCnt = oldInst->estimatePath;
        if (construction==Construction::NetAnchor) {
            // A far end minus the original pin offset is the preferred origin
            // of this FF for the corresponding wire under Manhattan length.
            auto &anchors=netAnchors[newInst->uniqueId];
            for (size_t i=0;i<oldInst->edges.size();++i) {
                const auto &pin=oldInst->instType->pins[i];
                if (pin.pinType!=Parser::PIN_TYPE::D && pin.pinType!=Parser::PIN_TYPE::Q) continue;
                for (const auto &other:oldInst->edges[i])
                    anchors.push_back(other.inst->getPinLocation(other.pinId)-pin.pos);
            }
        }

        for (int i = 0; i < numBits; i++) {
            auto newPin = std::make_shared<InstPin>(newInst, i);
            newInst->pins.emplace_back(newPin);
            initInstPins.emplace_back(newPin);
        }

        if (numBits == 1) {
            newInst->pins[0]->name = oldInst->name + "/D";
        } else {
            for (int i = 0; i < numBits; i++) {
                newInst->pins[i]->name = oldInst->name + "/D" + std::to_string(i);
            }
        }
        for (size_t i = 0; i < oldInst->slacks.size(); i++) {
            if (oldInst->instType->pins[i].pinType != Parser::PIN_TYPE::D) {
                continue;
            }
            std::string pinName = oldInst->instType->pins[i].name;
            int pinId = pinName.size() == 1 ? 0 : std::stoi(pinName.substr(1));
            newInst->pins[pinId]->initSlack = oldInst->slacks[i];
        }
        oldToNewInst[oldInst] = newInst;
        initInsts.emplace_back(newInst);
    }

    if (needTns) {
        // Construction only needs the latest incoming path at the original placement.
        // Keep its driver; all later trial moves use LocalTiming.
        struct CriticalInput {
            double arrival = -std::numeric_limits<double>::infinity();
            std::shared_ptr<InstPin> driver;
        };
        std::map<InstPin*, CriticalInput> latest;
        auto logicalPin = [&](const Parser::InstPin &pin) {
            const auto &name = pin.inst->instType->pins[pin.pinId].name;
            int bit = name.size() == 1 ? 0 : std::stoi(name.substr(1));
            return oldToNewInst.at(pin.inst)->pins.at(bit);
        };
        for (const auto &paths : problem.timingPaths) {
            for (const auto &path : paths) {
                auto receiver = logicalPin(path.receiverPin);
                auto d = receiver->getDPinLocation();
                std::shared_ptr<InstPin> driver;
                double arrival;
                if (path.type == 3) {
                    arrival = displacementDelay * (path.totalHPWL + d.distance(path.receiverFanin));
                } else {
                    driver = logicalPin(path.driverPin);
                    auto q = driver->getQPinLocation();
                    long length = path.type == 2 ? q.distance(d) :
                        q.distance(path.driverFanout) + path.totalHPWL + d.distance(path.receiverFanin);
                    arrival = driver->inst.lock()->getType()->qQinDelay + displacementDelay * length;
                }
                auto &best = latest[receiver.get()];
                if (arrival > best.arrival) best = {arrival, driver};
            }
        }
        for (const auto &pin : initInstPins) {
            const auto found = latest.find(pin.get());
            if (found != latest.end() && found->second.driver)
                found->second.driver->affectPins.insert(pin);
        }
    }

    suffixMap = std::vector<std::vector<int>>(
        graph.yCount, std::vector<int>(graph.xCount + 1, 0));
    for (int y = 0; y < graph.yCount; y++) {
        for (int x = graph.xCount - 1; x >= 0; x--) {
            suffixMap[y][x] = suffixMap[y][x + 1] + problem.isPosOccupied[x][y];
        }
    }

    for (auto& cell : cells) {
        cell->area = cell->oriWidth * cell->oriHeight;
        cell->width = (cell->oriWidth + graph.siteWidth - 1) / graph.siteWidth;
        cell->height = (cell->oriHeight + graph.siteHeight - 1) / graph.siteHeight;
    }

    clockGroups.resize(problem.bankableGroups.size());
    for (size_t i = 0; i < problem.bankableGroups.size(); i++) {
        for (auto oldInstPtr : problem.bankableGroups[i]) {
            clockGroups[i].insert(oldToNewInst[oldInstPtr]);
        }
    }
    sort(clockGroups.begin(), clockGroups.end(),
         [](const std::set<std::shared_ptr<Inst>, SharedInstComparator>& a,
            const std::set<std::shared_ptr<Inst>, SharedInstComparator>& b) {
             return a.size() > b.size();
         });
    for (auto& group : clockGroups) {
        for (auto& inst : group) {
            inst->setGroupId(&group - &clockGroups[0]);
        }
    }
    instMap = std::vector<std::vector<std::shared_ptr<Inst>>>(
        graph.xCount, std::vector<std::shared_ptr<Inst>>(graph.yCount));

    for (auto cell : cells) {
        cell->scorePerBit = (cell->power * beta + cell->area * Gamma) / cell->pins.size();
    }
}

void Solution::output(std::string outputFileDir) {
    std::ofstream outputFile;
    outputFile.open(outputFileDir.c_str());

    std::string instLocations, pinMapping;
    int ffCount = 0;
    for (auto& group : clockGroups) {
        for (auto instPtr : group) {
            std::string ffName = "myFlipFlop" + std::to_string(ffCount++);
            instPtr->setName(ffName);
            instLocations += "Inst " + ffName + " " + instPtr->getType()->name;
            auto loc = graph.getLoc(instPtr->getPos());
            instLocations += " " + std::to_string(loc.x) + " " + std::to_string(loc.y) + "\n";
            int numBits = instPtr->getNumPins();
            for (int i = 0; i < numBits; i++) {
                if (instPtr->pins[i]->mapPin.expired()) {
                    continue;
                }
                auto dPinName = instPtr->pins[i]->mapPin.lock()->name;
                auto qPinName = dPinName;
                if (dPinName.empty() || dPinName.find('/') == std::string::npos) {
                    continue;
                }
                qPinName[qPinName.find('/') + 1] = 'Q';
                auto clkPinName = dPinName.substr(0, dPinName.find('/')) + "/CLK";
                std::string extra = (numBits == 1 ? "" : std::to_string(i));
                pinMapping += dPinName + " map " + ffName + "/D" + extra + "\n";
                pinMapping += qPinName + " map " + ffName + "/Q" + extra + "\n";
                pinMapping += clkPinName + " map " + ffName + "/CLK\n";
            }
        }
    }
    outputFile << "CellInst " << ffCount << std::endl
               << instLocations << pinMapping;
    outputFile.close();
}

int Solution::getDis2BankedFF(std::shared_ptr<Inst> inst) {
    int dis = 0;
    for (int i = 0; i < inst->getNumPins(); i++) {
        auto originalLoc = inst->pins[i]->mapPin.lock()->getDPinLocation();
        auto current = inst->pins[i]->getDPinLocation();
        dis += current.distance(originalLoc);
    }
    return dis;
}

void Solution::getSortedCells() {
    for (auto cell : cells) {
        switch (cell->pins.size()) {
            case 1:
                if (!cells1b || cell->scorePerBit < cells1b->scorePerBit) {
                    cells1b = cell;
                }
                break;
            case 2:
                if (!cells2b || cell->scorePerBit < cells2b->scorePerBit) {
                    cells2b = cell;
                }
                break;
            case 4:
                if (!cells4b || cell->scorePerBit < cells4b->scorePerBit) {
                    cells4b = cell;
                }
                break;
        }
    }

    for (auto& cell : cells) {
        if (cell->pins.size() == 1 && std::abs(cell->scorePerBit - cells1b->scorePerBit) < 1) {
            replaceCells1b.emplace_back(cell);
        }
        if (cell->pins.size() == 2 && std::abs(cell->scorePerBit - cells2b->scorePerBit) < 1) {
            replaceCells2b.emplace_back(cell);
        }
        if (cell->pins.size() == 4 && std::abs(cell->scorePerBit - cells4b->scorePerBit) < 1) {
            replaceCells4b.emplace_back(cell);
        }
    }

    maxBankingLen = 4 * (cells1b->scorePerBit - cells4b->scorePerBit) / alpha / displacementDelay;
}

Point Solution::getInstCenter(std::shared_ptr<Inst> inst) {
    Point graphPos = graph.getLoc(inst->getPos());
    return Point(graphPos.x + inst->getType()->oriWidth / 2,
                 graphPos.y + inst->getType()->oriHeight / 2);
}

int Solution::getInst2PointDistanceByCenter(std::shared_ptr<Inst> inst1, Point pos) {
    Point p1 = getInstCenter(inst1);
    return std::abs(p1.x - pos.x) + std::abs(p1.y - pos.y);
}

int Solution::calcInstBankWeight(std::shared_ptr<Inst> inst1,
                                  std::shared_ptr<Inst> inst2) {
    int disX = std::min(
        std::abs(inst1->getPos().x - inst2->getPos().x - inst2->getSize().x),
        std::abs(inst1->getPos().x + inst1->getSize().x - inst2->getPos().x));
    int disY = std::min(
        std::abs(inst1->getPos().y - inst2->getPos().y - inst2->getSize().y),
        std::abs(inst1->getPos().y + inst1->getSize().y - inst2->getPos().y));
    return disX * graph.siteWidth + disY * graph.siteHeight;
}

double InstPin::distance(std::shared_ptr<InstPin> other) {
    return getDPinLocation().distance(other->getDPinLocation()) +
           getQPinLocation().distance(other->getQPinLocation());
}
