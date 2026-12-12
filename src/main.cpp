#include "algorithm.h"
#include <chrono>
#include <iostream>

#ifndef _WIN32
#include <cerrno>
#include <sys/wait.h>
#include <unistd.h>
#include <fstream>
#endif

static void solveBranch(Solution &solution, Parser::Problem &problem,
                        const std::string &mode, const std::string &output,
                        std::chrono::high_resolution_clock::time_point t1) {
    auto t2 = std::chrono::high_resolution_clock::now();

    solution.run();
    solution.refineTns(problem,mode);

    auto t3 = std::chrono::high_resolution_clock::now();
    std::cout << "Flow done." << std::endl;
    solution.output(output);
    auto t4 = std::chrono::high_resolution_clock::now();
    std::cout << "Time (s)"
              << "\n    init: "
              << int(1e-6 * std::chrono::duration_cast<std::chrono::microseconds>(
                                t2 - t1)
                                .count())
              << "\n    method: "
              << int(1e-6 * std::chrono::duration_cast<std::chrono::microseconds>(
                                t3 - t2)
                                .count())
              << "\n    output: "
              << int(1e-6 * std::chrono::duration_cast<std::chrono::microseconds>(
                                t4 - t3)
                                .count())
              << std::endl;
}

#ifndef _WIN32
// Parser workers have joined. The two donors inherit the same initialized
// placement and pin IDs; all branch writes are private through copy-on-write.
static int runDonor(Solution &solution, Parser::Problem &problem,
                    Solution::Construction branch, const char *output) {
    std::cout.flush();
    const pid_t pid = fork();
    if (pid < 0) { perror("fork"); return 1; }
    if (pid == 0) {
        solution.construction = branch;
        solveBranch(solution, problem, "combined", output, std::chrono::high_resolution_clock::now());
        std::cout.flush();
        _exit(0);
    }
    int status;
    while (waitpid(pid, &status, 0) < 0) {
        if (errno != EINTR) { perror("waitpid"); return 1; }
    }
    if (!WIFEXITED(status)) return 1;
    const int code = WEXITSTATUS(status);
    if (code == 0 && std::ifstream(output).peek() == EOF) return 1;
    return code;
}
#endif

int main(int argc, char *argv[]) {
    if (argc < 3 || argc > 6) {
        std::cerr << "Usage: " << argv[0] << " <input> <output> [combined|full|flow|row|mirror|anchor|packs|metric|bits|blend <donor> [second-donor]|shared <mirror-output> <bits-output>]\n";
        return 1;
    }
    std::string mode=argc>=4 ? argv[3] : "combined";
    Solution solution;
    const bool shared = mode == "shared";
    if (shared) {
        if (argc != 6) return 1;
        mode = "combined";
    } else if ((argc>=5)!=(mode=="blend")) return 1;
    if (mode=="blend") { solution.donorLayouts.assign(argv+4,argv+argc); mode="combined"; }
    if (mode=="bits") solution.construction=Solution::Construction::PerBit;
    if (mode=="mirror") solution.construction=Solution::Construction::Mirror;
    if (mode=="anchor") solution.construction=Solution::Construction::NetAnchor;
    if (mode=="metric") solution.construction=Solution::Construction::PhysicalDistance;
    if (mode=="packs") solution.construction=Solution::Construction::FullPacks;
    if (solution.construction!=Solution::Construction::Standard) mode="combined";
    if (mode!="full" && mode!="flow" && mode!="row" && mode!="combined") return 1;

    auto t1 = std::chrono::high_resolution_clock::now();
    Parser::Problem problem;
    problem.input(argv[1]);
    problem.outputFileName = argv[2];
    problem.ppaAnalyze();
    if (problem.needTns) {
        problem.buildGraph();
    }
    solution.initFromProblem(problem);

    solution.getSortedCells();
    if (shared) {
#ifndef _WIN32
        std::cout << "shared initialization: parse and initial timing prepared once\n";
        int code = runDonor(solution, problem, Solution::Construction::Mirror, argv[4]);
        if (code != 0) return code;
        code = runDonor(solution, problem, Solution::Construction::PerBit, argv[5]);
        solution.donorLayouts.push_back(argv[4]);
        if (code == 0) solution.donorLayouts.push_back(argv[5]);
        else if (code == 3)
            std::cout << "Bit donor could not be legalized; continuing with the mirror donor.\n";
        else return code;
#else
        return 1;
#endif
    }
    solveBranch(solution, problem, mode, argv[2], t1);
    return 0;
}
