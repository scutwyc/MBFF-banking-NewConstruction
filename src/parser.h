#ifndef PARSER_H
#define PARSER_H

#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace Parser {

    enum class PIN_TYPE { INPUT,
                          OUTPUT,
                          CLK,
                          D,
                          Q };

    enum class CELL_TYPE { FLIPFLOP,
                           GATE,
                           IO };

    struct Point {
        Point(int _x = 0, int _y = 0)
            : x(_x), y(_y) {
        }

        Point operator+(Point rhs) const {
            return Point(x + rhs.x, y + rhs.y);
        }
        Point operator-(Point rhs) const {
            return Point(x - rhs.x, y - rhs.y);
        }

        friend std::ostream &operator<<(std::ostream &out, const Point &p) {
            out << " (" << p.x << ", " << p.y << ") ";
            return out;
        }

        bool operator==(const Point &rhs) const {
            return x == rhs.x && y == rhs.y;
        }

        bool operator!=(const Point &rhs) const {
            return x != rhs.x || y != rhs.y;
        }

        bool operator<(const Point &rhs) const {
            return x + y < rhs.x + rhs.y;
        }

        int distance(Point p) {
            return abs(x - p.x) + abs(y - p.y);
        }

        int x, y;
    };

    struct Pin {
        PIN_TYPE pinType;
        Point pos;
        std::string name;
    };

    struct Cell {
        int findPin(std::string pinName);
        CELL_TYPE cellType;
        std::string name;
        std::vector<Pin> pins;
        int width, height, numBits;
        double power, qPinDelay;

        double scorePower, scoreArea, scoreTotal;
    };

    struct Inst;

    struct InstPin {
        InstPin() {}
        InstPin(std::shared_ptr<Inst> _inst, int _pinId)
            : inst(_inst), pinId(_pinId) {
        }
        std::shared_ptr<Inst> inst;
        int pinId = 0;

        bool operator!=(const InstPin &rhs) const {
            return inst != rhs.inst || pinId != rhs.pinId;
        }
    };

    struct TimingPath {

        int getOldHpwl();
        int getNewHpwl();
        int type;
        InstPin driverPin, receiverPin;
        Point driverFanout, receiverFanin;

        InstPin gateReceiverPin, gateDriverPin;
        long int totalHPWL;
    };

    struct FlipFlop;

    struct FFPin {
        FFPin(FlipFlop *_ff = nullptr, int _pinId = 0)
            : ff(_ff), pinId(_pinId) {
        }

        FlipFlop *ff;
        int pinId;
    };

    struct Inst {
        int findPin(std::string pinName);
        Point getPinLocation(int pinId);

        std::string name;
        std::shared_ptr<Cell> instType;
        Point pos;
        std::vector<std::vector<InstPin>> edges;
        int estimatePath = 0;
        std::vector<double> slacks;

        std::vector<std::vector<TimingPath>> receivePaths;
        void addPath(TimingPath path, int pinId);
    };

    struct GridGraph {
        bool isAligned(Point p);
        bool isInside(Point p);
        bool hasOverlap(Point a, Point b);
        std::tuple<int, int, int, int> getLocation(Point p, Point delta);

        Point lowerLeft, upperRight;
        int numX, numY, xLen, yLen;
    };

    class Problem {
    public:
        bool input(std::string inputFileDir);

        void groupBankableInsts();
        void buildGraph();

        void searchPaths(InstPin current, InstPin receiver, Point receiverFanin);
        void distinctPaths();
        int ppaAnalyze();

        GridGraph gridGraph;
        std::vector<std::shared_ptr<Cell>> cells;
        std::vector<std::shared_ptr<Inst>> insts;
        std::vector<TimingPath> timingPaths[8];
        std::vector<std::vector<std::shared_ptr<Inst>>> bankableGroups;
        std::map<std::string, int> cellName2Id;
        std::map<std::string, std::shared_ptr<Inst>> instNameToPtr;
        double displacementDelay, binMaxUtil, alpha, beta, Gamma, lambda;
        int dieSx, dieSy, dieEx, dieEy;
        int numPI, numPO, binWidth, binHeight;
        std::vector<std::vector<bool>> isPosOccupied;
        std::string inputFileDir, outputFileDir, outputFileName;

        bool needTns = false;
        bool needRelocate = true;
    };
}

#endif
