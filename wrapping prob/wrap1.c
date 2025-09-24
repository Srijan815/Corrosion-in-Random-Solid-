// 1-d (excel file generated)


#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define TRIALS 1000  // Number of Monte Carlo simulations

int **grid;
int *id, *sz;

// Function to allocate memory
void allocate_arrays(int L) {
    grid = (int **)malloc(L * sizeof(int *));
    if (!grid) {
        printf("Memory allocation failed for grid.\n");
        exit(1);
    }
    
    for (int i = 0; i < L; i++) {
        grid[i] = (int *)malloc(L * sizeof(int));
        if (!grid[i]) {
            printf("Memory allocation failed for grid row.\n");
            exit(1);
        }
    }

    id = (int *)malloc(L * L * sizeof(int));
    sz = (int *)malloc(L * L * sizeof(int));

    if (!id || !sz) {
        printf("Memory allocation failed for DSU structures.\n");
        exit(1);
    }
}

// Function to free allocated memory
void free_arrays(int L) {
    for (int i = 0; i < L; i++)
        free(grid[i]);
    free(grid);
    free(id);
    free(sz);
}

// DSU (Disjoint Set Union) find operation with path compression
int root(int x) {
    while (x != id[x]) {
        id[x] = id[id[x]];  // Path compression
        x = id[x];
    }
    return x;
}

// DSU union operation by size
void merge(int p, int q) {
    int rootP = root(p);
    int rootQ = root(q);
    if (rootP == rootQ) return;

    if (sz[rootP] < sz[rootQ]) {
        id[rootP] = rootQ;
        sz[rootQ] += sz[rootP];
    } else {
        id[rootQ] = rootP;
        sz[rootP] += sz[rootQ];
    }
}

// Initialize DSU for percolation detection
void identify_clusters(int L) {
    for (int i = 0; i < L * L; i++) {
        id[i] = i;
        sz[i] = 1;
    }

    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            if (!grid[i][j]) continue;
            int idx = i * L + j;
            if (i > 0 && grid[i - 1][j]) merge(idx, (i - 1) * L + j);
            if (j > 0 && grid[i][j - 1]) merge(idx, i * L + j - 1);
        }
    }
}

// Check for percolation (wrapping probability)
int wrapping_probability(int L) {
    int *top_roots = (int *)malloc(L * sizeof(int));
    int *bottom_roots = (int *)malloc(L * sizeof(int));
    
    if (!top_roots || !bottom_roots) {
        printf("Memory allocation failed for percolation check.\n");
        exit(1);
    }

    for (int j = 0; j < L; j++) {
        top_roots[j] = root(j);
        bottom_roots[j] = root((L - 1) * L + j);
    }

    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            if (top_roots[i] == bottom_roots[j]) {
                free(top_roots);
                free(bottom_roots);
                return 1;  // Percolation detected
            }
        }
    }

    free(top_roots);
    free(bottom_roots);
    return 0;
}

// Run Monte Carlo simulations for different densities
void run_simulations(int L, FILE *fp) {
    printf("Running simulations for L = %d...\n", L);
    allocate_arrays(L);

    for (double rho = 0.35; rho <= 0.65; rho += 0.01) {
        int wrap_count = 0;

        for (int trial = 0; trial < TRIALS; trial++) {
            for (int i = 0; i < L; i++)
                for (int j = 0; j < L; j++)
                    grid[i][j] = ((double)rand() / RAND_MAX) < rho ? 1 : 0;

            identify_clusters(L);
            wrap_count += wrapping_probability(L);
        }

        double wrapping_prob = (double)wrap_count / TRIALS;
        printf("ρ = %.2lf, W = %.3lf\n", rho, wrapping_prob);
        fprintf(fp, "%d,%.2lf,%.3lf\n", L, rho, wrapping_prob);  // CSV format
    }

    free_arrays(L);
}

// Main function
int main() {
    srand(time(NULL));
    FILE *fp = fopen("wrapping_prob_data.csv", "w");
    if (!fp) {
        printf("Error: Unable to open file for writing.\n");
        return 1;
    }

    // Write CSV header
    fprintf(fp, "L,ρ,W\n");

    int sizes[] = {16, 32, 64, 128, 256};
    for (int i = 0; i < 5; i++)
        run_simulations(sizes[i], fp);

    fclose(fp);
    printf("Data saved to wrapping_prob_data.csv\n");
    return 0;
}
