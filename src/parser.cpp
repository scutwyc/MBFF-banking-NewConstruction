#include "parser.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <queue>
#include <set>
#include <string>
#include <thread>
#include <vector>

using namespace Parser;

int distance(Point a, Point b) {
    return abs(a.x - b.x) + abs(a.y - b.y);
}

int Cell::findPin(std::string pinName) {
    for (size_t i = 0; i < pins.size(); i++) {
        if (pins[i].name == pinName) {
            return i;
        }
    }
    std::cerr << pinName << std::endl;
    std::cerr << name << " ERROR findPin" << std::endl;
    return -1;
}
int Inst::findPin(std::string pinName) {
    return instType->findPin(pinName);
}

Point Inst::getPinLocation(int pinId) {
    return pos + instType->pins[pinId].pos;
}

bool Problem::input(std::string inputFileDir) {
    this->inputFileDir = inputFileDir;
    std::ifstream inputFile;
    inputFile.open(inputFileDir.c_str());
    if (!inputFile) {
        std::cerr << "Error: cannot open input file " << inputFileDir << std::endl;
        return false;
    }
    std::string kwd;

    inputFile >> kwd >> alpha >> kwd >> beta >> kwd >> Gamma >> kwd >> lambda;
    inputFile >> kwd >> dieSx >> dieSy >> dieEx >> dieEy;

    auto inputCell = std::make_shared<Cell>();
    auto outputCell = std::make_shared<Cell>();
    inputCell->cellType = outputCell->cellType = CELL_TYPE::IO;
    inputFile >> kwd >> numPI;
    inputCell->pins.resize(numPI);
    for (int i = 0; i < numPI; i++) {
        inputFile >> kwd >> inputCell->pins[i].name >> inputCell->pins[i].pos.x >> inputCell->pins[i].pos.y;
    }

    inputFile >> kwd >> numPO;
    outputCell->pins.resize(numPO);
    for (int i = 0; i < numPO; i++) {
        inputFile >> kwd >> outputCell->pins[i].name >> outputCell->pins[i].pos.x >> outputCell->pins[i].pos.y;
    }
    cells = { inputCell, outputCell };

    int numPins;
    while (not inputFile.eof()) {
        auto cell = std::make_shared<Cell>();
        inputFile >> kwd;
        if (kwd == "FlipFlop") {
            cell->cellType = CELL_TYPE::FLIPFLOP;
            inputFile >> cell->numBits;
        } else if (kwd == "Gate") {
            cell->cellType = CELL_TYPE::GATE;
        } else {
            break;
        }
        inputFile >> cell->name >> cell->width >> cell->height >> numPins;
        cell->pins.resize(numPins);
        for (int i = 0; i < numPins; i++) {
            Pin& pin = cell->pins[i];
            inputFile >> kwd >> pin.name >> pin.pos.x >> pin.pos.y;
            switch (pin.name[0]) {
                case 'D': pin.pinType = PIN_TYPE::D; break;
                case 'Q': pin.pinType = PIN_TYPE::Q; break;
                case 'C': pin.pinType = PIN_TYPE::CLK; break;
                case 'I': pin.pinType = PIN_TYPE::INPUT; break;
                case 'O': pin.pinType = PIN_TYPE::OUTPUT; break;
                default:
                    std::cerr << "ERROR: unknown pin type. pin = " << pin.name << std::endl;
                    exit(-1);
            }
        }
        cells.emplace_back(std::move(cell));
    }
    for (size_t i = 0; i < cells.size(); i++) {
        cellName2Id[cells[i]->name] = i;
    }

    int numInsts;
    std::string cellName;
    inputFile >> numInsts;
    insts.resize(numInsts + 2);
    for (int i = 0; i < numInsts + 2; i++) {
        insts[i] = std::make_shared<Inst>();
    }
    insts[0]->instType = cells[0];
    insts[1]->instType = cells[1];

    for (int i = 0; i < numInsts; i++) {
        auto inst = insts[i + 2];
        inputFile >> kwd >> inst->name >> cellName >> inst->pos.x >> inst->pos.y;
        inst->instType = cells[cellName2Id[cellName]];
    }
    for (auto inst : insts) {
        inst->edges.resize(inst->instType->pins.size());
        if (inst->instType->cellType == CELL_TYPE::FLIPFLOP) {
            inst->slacks.resize(inst->instType->pins.size());
            inst->receivePaths.resize(inst->instType->pins.size());
        }
        instNameToPtr[inst->name] = inst;
    }

    int numNets, pinId;
    std::shared_ptr<Inst> instPtr;
    InstPin driverPin;
    std::string pinName;
    inputFile >> kwd >> numNets;

    while (numNets--) {
        inputFile >> kwd >> kwd >> numPins;
        std::vector<std::shared_ptr<Inst>> bankableGroup;
        for (int i = 0; i < numPins; i++) {
            inputFile >> kwd >> pinName;
            if (pinName.find('/') != std::string::npos) {
                instPtr = instNameToPtr[pinName.substr(0, pinName.find('/'))];
                pinName = pinName.substr(pinName.find('/') + 1);
                pinId = instPtr->findPin(pinName);
            } else {
                instPtr = pinName[0] == 'I' ? insts[0] : insts[1];
                pinId = instPtr->findPin(pinName);
            }
            if (pinName == "CLK") {
                bankableGroup.emplace_back(instPtr);
            }
            if (i == 0) {
                driverPin = InstPin(instPtr, pinId);
            } else if (pinName != "CLK") {
                driverPin.inst->edges[driverPin.pinId].emplace_back(InstPin(instPtr, pinId));
                instPtr->edges[pinId].emplace_back(driverPin);
                int weight = 1;
                if (instPtr->instType->cellType == CELL_TYPE::FLIPFLOP) {
                    weight = 1;
                }
                if (instPtr->instType->cellType == CELL_TYPE::GATE) {
                    weight = 5;
                }
                if (instPtr->instType->cellType == CELL_TYPE::IO) {
                    weight = 0;
                }
                driverPin.inst->estimatePath += weight;
            }
        }
        if (!bankableGroup.empty()) {
            bankableGroups.emplace_back(std::move(bankableGroup));
        }
    }

    inputFile >> kwd >> binWidth >> kwd >> binHeight >> kwd >> binMaxUtil;

    {
        std::vector<std::tuple<int, int, int, int, int>> rows;
        while (not inputFile.eof()) {
            inputFile >> kwd;
            if (kwd != "PlacementRows") {
                break;
            }
            std::tuple<int, int, int, int, int> row;
            inputFile >> std::get<0>(row) >> std::get<1>(row) >> std::get<2>(row) >> std::get<3>(row) >> std::get<4>(row);
            rows.emplace_back(row);
        }
        for (size_t i = 1; i < rows.size(); i++) {
            if (std::get<2>(rows[i]) != std::get<2>(rows[i - 1]) ||
                std::get<3>(rows[i]) != std::get<3>(rows[i - 1]) ||
                std::get<4>(rows[i]) != std::get<4>(rows[i - 1])) {
                std::cerr << "ERROR: placement rows have different dimensions" << std::endl;
                exit(1);
            }
        }
        gridGraph.xLen = std::get<2>(rows[0]);
        gridGraph.yLen = std::get<3>(rows[0]);
        gridGraph.numX = std::get<4>(rows[0]);
        gridGraph.numY = rows.size();
        gridGraph.lowerLeft = Point(std::get<0>(rows[0]), std::get<1>(rows[0]));
        gridGraph.upperRight = gridGraph.lowerLeft + Point(gridGraph.numX * gridGraph.xLen, gridGraph.numY * gridGraph.yLen);
    }

    inputFile >> displacementDelay;

    while (not inputFile.eof()) {
        inputFile >> kwd;
        if (kwd != "QpinDelay") {
            break;
        }
        inputFile >> cellName;
        inputFile >> cells[cellName2Id[cellName]]->qPinDelay;
    }
    while (not inputFile.eof()) {
        if (kwd != "TimingSlack") {
            break;
        }
        std::string instName, pinName;
        inputFile >> instName >> pinName;
        auto inst = instNameToPtr[instName];
        inputFile >> inst->slacks[inst->findPin(pinName)];
        inputFile >> kwd;
    }

    while (not inputFile.eof()) {
        if (kwd != "GatePower") {
            break;
        }
        inputFile >> cellName;
        inputFile >> cells[cellName2Id[cellName]]->power;
        inputFile >> kwd;
    }

    isPosOccupied = std::vector<std::vector<bool>>(gridGraph.numX, std::vector<bool>(gridGraph.numY, false));
    for (auto& inst : insts) {
        if (inst->instType->cellType != CELL_TYPE::GATE) {
            continue;
        }
        auto [minX, minY, maxX, maxY] = gridGraph.getLocation(inst->pos, Point(inst->instType->width, inst->instType->height));
        for (int x = minX; x < maxX; x++) {
            for (int y = minY; y < maxY; y++) {
                isPosOccupied[x][y] = true;
            }
        }
    }

    return true;
}

void Problem::searchPaths(InstPin startPin, InstPin receiver, Point receiverFanin) {
    struct node {
        InstPin instPin;
        long int totalHPWL;
    };
    struct visitedNode {
        int visitCount;
        long long maxHPWL;
    };

    std::queue<node> q;
    std::map<std::shared_ptr<Inst>, visitedNode> visited;

    q.push(node({ startPin, 0 }));
    while (!q.empty()) {
        node head = q.front();

        InstPin current = head.instPin;
        long int currentHPWL = head.totalHPWL;

        q.pop();
        if (visited.find(current.inst) != visited.end()) {
            visited[current.inst].visitCount++;
            if (currentHPWL >= visited[current.inst].maxHPWL) {
                visited[current.inst].maxHPWL = currentHPWL;
            } else {
                continue;
            }
        } else {
            visited[current.inst] = visitedNode{ 1, currentHPWL };
        }
        const auto& currentPins = current.inst->instType->pins;
        for (size_t pinId = 0; pinId < currentPins.size(); pinId++) {
            if (currentPins[pinId].pinType != PIN_TYPE::INPUT) {
                continue;
            }
            for (auto edge : current.inst->edges[pinId]) {
                if (edge.inst->instType->cellType == CELL_TYPE::FLIPFLOP) {
                    TimingPath path;
                    path.type = 1;
                    path.driverPin = edge;
                    path.receiverPin = receiver;
                    path.driverFanout = current.inst->getPinLocation(pinId);
                    path.gateReceiverPin = InstPin(current.inst, pinId);
                    path.receiverFanin = receiverFanin;
                    path.gateDriverPin = startPin;
                    path.totalHPWL = currentHPWL;
                    receiver.inst->addPath(path, receiver.pinId);
                } else {
                    if (edge.inst->instType->cellType == CELL_TYPE::IO) {
                        TimingPath path;
                        path.type = 3;
                        path.driverPin = edge;
                        path.receiverPin = receiver;
                        path.receiverFanin = receiverFanin;
                        path.totalHPWL = currentHPWL + distance(current.inst->getPinLocation(pinId), edge.inst->getPinLocation(edge.pinId));
                        receiver.inst->addPath(path, receiver.pinId);
                        continue;
                    }
                    q.push(node({ InstPin(edge.inst, edge.pinId),
                                 currentHPWL + distance(current.inst->getPinLocation(pinId), edge.inst->getPinLocation(edge.pinId)) }));
                }
            }
        }
    }
}

void Problem::buildGraph() {
    auto run = [&](int threadIdx) {
        for (size_t i = threadIdx; i < insts.size(); i += 8) {
            auto inst = insts[i];
            if (inst->instType->cellType != CELL_TYPE::FLIPFLOP) {
                continue;
            }
            const auto& pins = inst->instType->pins;
            for (size_t pinId = 0; pinId < pins.size(); pinId++) {
                if (pins[pinId].pinType != PIN_TYPE::D) {
                    continue;
                }
                for (auto edge : inst->edges[pinId]) {
                    if (edge.inst->instType->cellType == CELL_TYPE::FLIPFLOP) {
                        TimingPath path;
                        path.type = 2;
                        path.driverPin = edge;
                        path.receiverPin = InstPin(inst, pinId);
                        path.totalHPWL = 0;
                        inst->addPath(path, pinId);
                        continue;
                    }
                    if (edge.inst->instType->cellType == CELL_TYPE::IO) {
                        TimingPath path;
                        path.type = 3;
                        path.receiverPin = InstPin(inst, pinId);
                        path.receiverFanin = edge.inst->getPinLocation(edge.pinId);
                        path.totalHPWL = 0;
                        inst->addPath(path, pinId);
                        continue;
                    }
                    if (edge.inst->instType->pins[edge.pinId].pinType != PIN_TYPE::OUTPUT) {
                        std::cerr << inst->name << " " << edge.inst->name << std::endl;
                        std::cerr << "Edge error!" << std::endl;
                        exit(0);
                    }
                    searchPaths(edge, InstPin(inst, pinId), edge.inst->getPinLocation(edge.pinId));
                }
            }
        }
    };

    std::vector<std::thread> threads;
    for (int i = 0; i < 8; i++) {
        threads.emplace_back(run, i);
    }
    for (auto& thread : threads) {
        thread.join();
    }
    for (size_t i = 0; i < insts.size(); i++) {
        auto inst = insts[i];
        if (inst->instType->cellType != CELL_TYPE::FLIPFLOP) {
            continue;
        }
        for (size_t pinId = 0; pinId < inst->instType->pins.size(); pinId++) {
            for (auto& path : inst->receivePaths[pinId]) {
                timingPaths[i % 8].emplace_back(path);
            }
        }
    }
}

std::tuple<int, int, int, int> GridGraph::getLocation(Point p, Point delta) {
    int minX = (p.x - lowerLeft.x) / xLen;
    int minY = (p.y - lowerLeft.y) / yLen;
    int maxX = minX + (delta.x + xLen - 1) / xLen;
    int maxY = minY + (delta.y + yLen - 1) / yLen;
    return std::make_tuple(minX, minY, maxX, maxY);
}

void Inst::addPath(TimingPath path, int pinId) {
    bool find = false;
    for (auto& receivePath : receivePaths[pinId]) {
        if (receivePath.type != path.type) continue;
        if (receivePath.receiverPin != path.receiverPin) continue;
        if (receivePath.driverPin != path.driverPin) continue;
        if (receivePath.type == 1) {
            if (receivePath.driverFanout != path.driverFanout) continue;
            if (receivePath.receiverFanin != path.receiverFanin) continue;
        } else if (receivePath.type == 3) {
            if (receivePath.receiverFanin != path.receiverFanin) continue;
        }
        receivePath.totalHPWL = std::max(receivePath.totalHPWL, path.totalHPWL);
        find = true;
        break;
    }
    if (!find) {
        receivePaths[pinId].emplace_back(path);
    }
}

int Problem::ppaAnalyze() {
    std::shared_ptr<Cell> cells1b = nullptr, cells2b = nullptr, cells4b = nullptr;
    for (auto cell : cells) {
        if (cell->cellType != CELL_TYPE::FLIPFLOP) {
            continue;
        }
        cell->scorePower = cell->power * beta;
        cell->scoreArea = cell->width * cell->height * Gamma;
        cell->scoreTotal = cell->scoreArea + cell->scorePower;

        if (cell->numBits == 1) {
            if (!cells1b || cells1b->scoreTotal > cell->scoreTotal) {
                cells1b = cell;
            }
        }
        if (cell->numBits == 2) {
            if (!cells2b || cells2b->scoreTotal > cell->scoreTotal) {
                cells2b = cell;
            }
        }
        if (cell->numBits == 4) {
            if (!cells4b || cells4b->scoreTotal > cell->scoreTotal) {
                cells4b = cell;
            }
        }
    }

    int maxBankingLen = (cells1b->scoreArea - cells4b->scoreArea / 4) / alpha / displacementDelay;
    needTns = maxBankingLen < std::max(gridGraph.xLen, gridGraph.yLen);
    needRelocate = ((4 * cells1b->scoreTotal - cells4b->scoreTotal) / alpha / displacementDelay) < (dieEx + dieEy - dieSx - dieSy);

    return 0;
}
