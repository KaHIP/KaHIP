/******************************************************************************
 * kaffpa_threads_test.cpp
 *
 * Regression test: kaffpa must be callable from several threads at once. The
 * reuse caches of a partitioning call used to be one copy per process, so
 * concurrent calls handed out the same scratch buffer and crashed with a
 * segfault or a glibc "free(): invalid size" abort.
 *
 * Source of KaHIP -- Karlsruhe High Quality Partitioning.
 *****************************************************************************/

#include <algorithm>
#include <cstdio>
#include <thread>
#include <vector>

#include "kaHIP_interface.h"

// a ring plus chords, unit weights: connected, cheap to build, same graph every run
static void build_graph(int n, std::vector<kahip_idx> & xadj, std::vector<kahip_idx> & adjncy) {
        std::vector< std::vector<int> > adj(n);
        for( int v = 0; v < n; v++ ) {
                for( int k = 1; k <= 3; k++ ) {
                        int u = (int)(((long long)v * k * 7919LL + k) % n);
                        if( u == v ) u = (v + k) % n;
                        adj[v].push_back(u);
                        adj[u].push_back(v);
                }
                int next = (v + 1) % n;
                adj[v].push_back(next);
                adj[next].push_back(v);
        }

        xadj.clear();
        adjncy.clear();
        xadj.push_back(0);
        for( int v = 0; v < n; v++ ) {
                std::sort(adj[v].begin(), adj[v].end());
                adj[v].erase(std::unique(adj[v].begin(), adj[v].end()), adj[v].end());
                for( size_t i = 0; i < adj[v].size(); i++ ) {
                        if( adj[v][i] != v ) adjncy.push_back((kahip_idx)adj[v][i]);
                }
                xadj.push_back((kahip_idx)adjncy.size());
        }
}

static long partition_once(const std::vector<kahip_idx> & xadj, const std::vector<kahip_idx> & adjncy,
                           int n, int nparts, int seed, int mode) {
        std::vector<kahip_idx> my_xadj(xadj);
        std::vector<kahip_idx> my_adjncy(adjncy);
        std::vector<int>       part(n, 0);

        int       nn        = n;
        int       k         = nparts;
        double    imbalance = 0.03;
        kahip_idx edgecut   = 0;

        kaffpa(&nn, NULL, my_xadj.data(), NULL, my_adjncy.data(), &k, &imbalance,
               true, seed, mode, &edgecut, part.data());

        // every node must land in a block
        for( int v = 0; v < n; v++ ) {
                if( part[v] < 0 || part[v] >= nparts ) return -1;
        }
        return (long)edgecut;
}

int main() {
        const int N        = 2000;
        const int NPARTS   = 4;
        const int NTHREADS = 8;
        const int ROUNDS   = 2;
        // every preconfiguration: each one crashed before the caches became per thread
        const int MODES[8] = { FAST, ECO, STRONG, FASTSOCIAL, ECOSOCIAL, STRONGSOCIAL,
                               ULTRA, ULTRASOCIAL };
        const int NMODES   = 8;

        std::vector<kahip_idx> xadj, adjncy;
        build_graph(N, xadj, adjncy);

        int failures = 0;
        for( int m = 0; m < NMODES; m++ ) {
                const int mode = MODES[m];

                std::vector<long> results(NTHREADS * ROUNDS, -1);
                std::vector<std::thread> threads;
                for( int t = 0; t < NTHREADS; t++ ) {
                        threads.push_back(std::thread([&, t]() {
                                for( int r = 0; r < ROUNDS; r++ ) {
                                        results[t * ROUNDS + r] =
                                                partition_once(xadj, adjncy, N, NPARTS, t * 1000 + r, mode);
                                }
                        }));
                }
                for( size_t i = 0; i < threads.size(); i++ ) threads[i].join();

                int bad = 0;
                for( size_t i = 0; i < results.size(); i++ ) {
                        if( results[i] < 0 ) bad++;
                }
                printf("mode %d: %d of %d concurrent calls returned a valid partition\n",
                       mode, (int)results.size() - bad, (int)results.size());
                failures += bad;
        }

        if( failures ) {
                printf("FAILED: %d concurrent calls returned an invalid partition\n", failures);
                return 1;
        }
        printf("kaffpa_threads_test passed\n");
        return 0;
}
