// *******************************************************************
//      file with specific functions to solve the Constrained Forest
//      Problem (CFP): minimum-weight spanning forest in which every
//      connected component is a tree with at least k vertices
// *******************************************************************
#ifndef _PROBLEM_H
#define _PROBLEM_H

//----------------- DEFINITION OF PROBLEM SPECIFIC TYPES -----------------------

struct TProblemData
{
    int n;                                      // size of the RKO vector (= number of edges)

    // other variables of the problem at hand
    int nV;                                     // number of vertices
    int nE;                                     // number of edges
    int k;                                      // minimum number of vertices per component (command line)
    std::vector <int> eu;                       // first endpoint of each edge
    std::vector <int> ev;                       // second endpoint of each edge
    std::vector <int> w;                        // weight of each edge
};

// penalty per unit of violation of a cut in the pool (lambda of eq. 2.4)
const double LAMBDA = 100000.0;

// tolerance used to decide whether a cut is violated
const double EPS_VIOL = 1e-6;


//-------------------------- FUNCTIONS OF SPECIFIC PROBLEM --------------------------


/************************************************************************************
 Method: ReadData
 Description: read the input data
              Format: n followed by an n x n matrix of integer weights.
              Edge {i,j} exists if M[i][j] > 0 or M[j][i] > 0, which covers both the
              complete symmetric matrices (crd*) and the upper-triangular ones (test1).
              k is not in the file: it is set in main from the command line.
*************************************************************************************/
void ReadData(char name[], TProblemData &data)
{
    FILE *arq;
    arq = fopen(name,"r");

    if (arq == NULL)
    {
        printf("\nERROR: File (%s) not found!\n",name);
        getchar();
        exit(1);
    }

    // => read data
    if (fscanf(arq, "%d", &data.nV) != 1 || data.nV < 2)
    {
        printf("\nERROR: invalid number of vertices in %s\n", name);
        exit(1);
    }

    std::vector <int> M(data.nV * data.nV);
    for (int i = 0; i < data.nV * data.nV; i++)
    {
        if (fscanf(arq, "%d", &M[i]) != 1)
        {
            printf("\nERROR: weight matrix of %s is incomplete\n", name);
            exit(1);
        }
    }
    fclose(arq);

    // number the edges i < j
    data.eu.clear();
    data.ev.clear();
    data.w.clear();
    for (int i = 0; i < data.nV; i++)
    {
        for (int j = i + 1; j < data.nV; j++)
        {
            int wij = std::max(M[i * data.nV + j], M[j * data.nV + i]);
            if (wij > 0)
            {
                data.eu.push_back(i);
                data.ev.push_back(j);
                data.w.push_back(wij);
            }
        }
    }
    data.nE = (int)data.w.size();

    // define the random-key vector size: one key per edge
    data.n = data.nE;
}

/************************************************************************************
 Method: Decoder
 Description: mapping the random-key solution into a problem solution
              x_e = 1 if phi_e >= 0.5, and 0 otherwise
*************************************************************************************/
double Decoder(TSol &s, const TProblemData &data)
{
    // create a solution of the CFP
    std::vector <int> sol(data.n, 0);
    for (int i = 0; i < data.n; i++)
    {
        if (s.rk[i] >= 0.5)
            sol[i] = 1;
    }

    // calculate the objective function value (minimization)
    double cost = 0;
    for (int i = 0; i < data.n; i++)
    {
        if (sol[i] == 1)
            cost += data.w[i];
    }

    // Penalise solution according to constraints within pool:
    // the intensity of the violation is the left-hand side computed with the ORIGINAL
    // random keys minus the right-hand side, multiplied by lambda
    if (useCutPool)
    {
        #pragma omp critical(pool_lock)
        {
            for (const auto &[_, cut] : constraintPool){
                double lhs = 0.0;
                for (int i = 0; i < data.n; ++i) {
                    lhs += s.rk[i] * cut.coeff[i];
                }
                double infeasibility = lhs - cut.rhs;
                cost += LAMBDA * (infeasibility > 0.0 ? infeasibility : 0.0);
            }
        }
    }

    return cost;
}


/************************************************************************************
 Method: Separate
 Description: Problem-specific separation method to generate violated cuts (d^T x <= rhs)
              Returns a set of violated cuts for the given solution.

              Heuristic separation of the two exponential families of the CFP:
              1. round phi only to build G' = (V, {e : phi_e >= 0.5});
              2. find the connected components C of G' by BFS;
              3. measure the violation of each family with the ORIGINAL values of phi,
                 over every edge of E (including those rounded to 0):
                 (F) sum_{E(C)} phi_e > |C| - 1
                     -> cut  sum_{E(C)} x_e <= |C| - 1
                 (S) sum_{E(C)} phi_e + sum_{delta(C)} phi_e < |C| - floor(|C|/k),  |C| >= 2
                     -> cut -sum_{E(C) U delta(C)} x_e <= -|C| + floor(|C|/k)
              Only violated cuts are returned. Duplicates across solutions are handled
              by UpdatePoolConstraints.
*************************************************************************************/
std::vector<TConstr> Separate(const TSol &s, const TProblemData &data)
{
    std::vector<TConstr> cuts;

    const int nV = data.nV;

    // Separate runs concurrently in several threads and data is shared and const:
    // each thread allocates its own buffers once and only updates them afterwards
    thread_local std::vector <char> adj;            // adjacency matrix of G' (nV x nV)
    thread_local std::vector <int>  comp;           // component of each vertex
    thread_local std::vector <int>  queue;          // BFS queue
    thread_local std::vector <int>  compSize;       // number of vertices of each component
    thread_local std::vector <double> sumIn;        // sum of phi over E(C)
    thread_local std::vector <double> sumCut;       // sum of phi over delta(C)

    if ((int)comp.size() != nV)
    {
        adj.assign(nV * nV, 0);
        comp.assign(nV, -1);
        queue.assign(nV, 0);
        compSize.assign(nV, 0);
        sumIn.assign(nV, 0.0);
        sumCut.assign(nV, 0.0);
    }

    // 1. build G' from the rounded keys
    std::fill(adj.begin(), adj.end(), 0);
    for (int e = 0; e < data.nE; e++)
    {
        if (s.rk[e] >= 0.5)
        {
            adj[data.eu[e] * nV + data.ev[e]] = 1;
            adj[data.ev[e] * nV + data.eu[e]] = 1;
        }
    }

    // 2. connected components of G' by (iterative) BFS
    std::fill(comp.begin(), comp.end(), -1);
    int nComp = 0;
    for (int r = 0; r < nV; r++)
    {
        if (comp[r] != -1) continue;

        int head = 0, tail = 0;
        queue[tail++] = r;
        comp[r] = nComp;
        while (head < tail)
        {
            int u = queue[head++];
            for (int v = 0; v < nV; v++)
            {
                if (adj[u * nV + v] && comp[v] == -1)
                {
                    comp[v] = nComp;
                    queue[tail++] = v;
                }
            }
        }
        compSize[nComp] = tail;
        nComp++;
    }

    // 3. sums of the ORIGINAL phi over E(C) and delta(C), for every component at once
    std::fill(sumIn.begin(), sumIn.begin() + nComp, 0.0);
    std::fill(sumCut.begin(), sumCut.begin() + nComp, 0.0);
    for (int e = 0; e < data.nE; e++)
    {
        int cu = comp[data.eu[e]];
        int cv = comp[data.ev[e]];
        if (cu == cv)
            sumIn[cu] += s.rk[e];
        else
        {
            sumCut[cu] += s.rk[e];
            sumCut[cv] += s.rk[e];
        }
    }

    // key of a cut: family letter + rhs + mask of the edges with nonzero coefficient.
    // It identifies the inequality itself, so two vertex sets that yield the same
    // inequality (possible in sparse graphs) get the same key
    auto cutKey = [&](char family, const TConstr &cut) {
        std::string key = family + std::to_string((int)cut.rhs) + '|';
        key.reserve(key.size() + data.nE);
        for (int e = 0; e < data.nE; e++)
            key += (cut.coeff[e] != 0.0 ? '1' : '0');
        return key;
    };

    // 4. test both families in each component and build the violated cuts
    for (int c = 0; c < nComp; c++)
    {
        int size = compSize[c];

        // (F) subtour elimination: sum_{E(C)} x_e <= |C| - 1
        if (sumIn[c] > size - 1 + EPS_VIOL)
        {
            TConstr cut { };
            cut.coeff.assign(data.n, 0.0);
            for (int e = 0; e < data.nE; e++)
            {
                if (comp[data.eu[e]] == c && comp[data.ev[e]] == c)
                    cut.coeff[e] = 1.0;
            }
            cut.rhs = size - 1;
            cut.key = cutKey('F', cut);
            cuts.push_back(cut);
        }

        // (S) minimum component size: sum_{E(C) U delta(C)} x_e >= |C| - floor(|C|/k)
        if (size >= 2)
        {
            int rhsS = size - size / data.k;
            if (sumIn[c] + sumCut[c] < rhsS - EPS_VIOL)
            {
                TConstr cut { };
                cut.coeff.assign(data.n, 0.0);
                for (int e = 0; e < data.nE; e++)
                {
                    if (comp[data.eu[e]] == c || comp[data.ev[e]] == c)
                        cut.coeff[e] = -1.0;
                }
                cut.rhs = -rhsS;
                cut.key = cutKey('S', cut);
                cuts.push_back(cut);
            }
        }
    }

    return cuts;
}

/************************************************************************************
 Method: CheckSolution
 Description: Independent of the cut pool: decodes s and checks whether x is a
              k-forest (no cycle and every component with at least k vertices).
              Returns the real cost (without penalties) and the number of edges in
              cycles / components smaller than k.
*************************************************************************************/
struct TCheck
{
    double cost = 0.0;          // sum of w_e x_e
    int nEdges = 0;             // number of edges with x_e = 1
    int nComp = 0;              // number of components
    int nCycleEdges = 0;        // edges that close a cycle
    int nSmallComp = 0;         // components with fewer than k vertices
    bool feasible = false;
};

TCheck CheckSolution(const TSol &s, const TProblemData &data)
{
    TCheck chk;

    // union-find over the vertices
    std::vector <int> parent(data.nV), size(data.nV, 1);
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](int a) {
        while (parent[a] != a) { parent[a] = parent[parent[a]]; a = parent[a]; }
        return a;
    };

    for (int e = 0; e < data.nE; e++)
    {
        if (s.rk[e] < 0.5) continue;
        chk.cost += data.w[e];
        chk.nEdges++;
        int a = find(data.eu[e]), b = find(data.ev[e]);
        if (a == b) { chk.nCycleEdges++; continue; }
        if (size[a] < size[b]) std::swap(a, b);
        parent[b] = a;
        size[a] += size[b];
    }

    for (int v = 0; v < data.nV; v++)
    {
        if (find(v) != v) continue;
        chk.nComp++;
        if (size[v] < data.k) chk.nSmallComp++;
    }

    chk.feasible = (chk.nCycleEdges == 0 && chk.nSmallComp == 0);
    return chk;
}

/************************************************************************************
 Method: PrintSolution
 Description: Write the decoded forest (edges, real cost and feasibility) in a file
*************************************************************************************/
void PrintSolution(FILE *out, const TSol &s, const TProblemData &data)
{
    TCheck chk = CheckSolution(s, data);

    fprintf(out, "\nk: %d", data.k);
    fprintf(out, "\nEdges (%d):", chk.nEdges);
    for (int e = 0; e < data.nE; e++)
    {
        if (s.rk[e] >= 0.5)
            fprintf(out, " (%d,%d)", data.eu[e], data.ev[e]);
    }
    fprintf(out, "\nCost: %.0lf", chk.cost);
    fprintf(out, "\nComponents: %d", chk.nComp);
    fprintf(out, "\nFeasible: %s", chk.feasible ? "yes" : "no");
    if (!chk.feasible)
        fprintf(out, " (cycle edges: %d, components with fewer than k vertices: %d)",
                chk.nCycleEdges, chk.nSmallComp);
}

/************************************************************************************
 Method: FreeMemoryProblem
 Description: Free local memory allocate by Problem
*************************************************************************************/
void FreeMemoryProblem(TProblemData &data){
    data.eu.clear();
    data.ev.clear();
    data.w.clear();
}

#endif
