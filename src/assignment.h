#pragma once
#include <algorithm>
#include <limits>
#include <vector>

// Primal-dual shortest augmenting paths for unit-capacity bipartite flow.
// All slots must be filled; return the column chosen for each row.
inline std::vector<int> minimumCostAssignment(const std::vector<std::vector<double>> &cost) {
    const int n=cost.size();
    const double infinity=std::numeric_limits<double>::infinity();
    std::vector<double> left(n+1),right(n+1);
    std::vector<int> matched(n+1),parent(n+1);
    for (int row=1;row<=n;++row) {
        matched[0]=row;
        int col=0;
        std::vector<bool> visited(n+1);
        std::vector<double> distance(n+1,infinity);
        do {
            visited[col]=true;
            int i=matched[col],next=0;
            double step=infinity;
            for (int j=1;j<=n;++j) if (!visited[j]) {
                double reduced=cost[i-1][j-1]-left[i]-right[j];
                if (reduced<distance[j]) {distance[j]=reduced; parent[j]=col;}
                if (distance[j]<step) {step=distance[j]; next=j;}
            }
            for (int j=0;j<=n;++j) {
                if (visited[j]) {left[matched[j]]+=step; right[j]-=step;}
                else distance[j]-=step;
            }
            col=next;
        } while (matched[col]);
        do {
            int prev=parent[col];
            matched[col]=matched[prev];
            col=prev;
        } while (col);
    }
    std::vector<int> assignment(n);
    for (int j=1;j<=n;++j) assignment[matched[j]-1]=j-1;
    return assignment;
}
