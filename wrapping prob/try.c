#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define MAX 10000

int L;
int samples;
float p;

int parent[MAX * MAX];
int rank[MAX * MAX];
int grid[MAX * MAX];

void make_set(int x) {
    parent[x] = x;
    rank[x] = 0;
}

int find(int x) {
    if (x != parent[x])
        parent[x] = find(parent[x]);
    return parent[x];
}

void union_sets(int x, int y) {
    int root_x = find(x);
    int root_y = find(y);
    if (root_x != root_y) {
        if (rank[root_x] < rank[root_y]) {
            parent[root_x] = root_y;
        } else {
            parent[root_y] = root_x;
            if (rank[root_x] == rank[root_y])
                rank[root_x]++;
        }
    }
}

void initialize_grid() {
    for (int i = 0; i < L * L; i++) {
        grid[i] = ((float)rand() / RAND_MAX) < p ? 1 : 0;
        make_set(i);
    }
}

void connect_grid() {
    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            if (grid[i * L + j]) {
                if (i + 1 < L && grid[(i + 1) * L + j])
                    union_sets(i * L + j, (i + 1) * L + j);
                if (j + 1 < L && grid[i * L + (j + 1)])
                    union_sets(i * L + j, i * L + (j + 1));
            }
        }
    }
}

void check_wrapping(int* vertical, int* horizontal) {
    int top[L], bottom[L], left[L], right[L];

    for (int i = 0; i < L; i++) {
        top[i] = grid[i] ? find(i) : -1;
        bottom[i] = grid[(L - 1) * L + i] ? find((L - 1) * L + i) : -1;
        left[i] = grid[i * L] ? find(i * L) : -1;
        right[i] = grid[i * L + L - 1] ? find(i * L + L - 1) : -1;
    }

    *vertical = 0;
    *horizontal = 0;

    for (int i = 0; i < L; i++) {
        for (int j = 0; j < L; j++) {
            if (top[i] != -1 && top[i] == bottom[j]) *vertical = 1;
            if (left[i] != -1 && left[i] == right[j]) *horizontal = 1;
        }
    }
}

int main() {
    srand(time(NULL));

    // USER INPUT for L and samples
    printf("Enter lattice size L (e.g., 64, 128, etc.): ");
    scanf("%d", &L);

    if (L * L > MAX * MAX) {
        printf("L too large! Increase MAX in the code.\n");
        return 1;
    }

    printf("Enter number of samples (e.g., 20000, 50000): ");
    scanf("%d", &samples);

    FILE* fp = fopen("wrap_output.csv", "w");
    if (fp == NULL) {
        printf("Failed to create file\n");
        return 1;
    }

    fprintf(fp, "Lattice Size,Occupied Fraction (ρ),Vertical Wrap,Horizontal Wrap,Total Wrap\n");

    for (int occ = 1; occ <= 100; occ++) {
        p = occ / 100.0;
        int v_wrap_count = 0;
        int h_wrap_count = 0;
        int total_wrap = 0;

        for (int s = 0; s < samples; s++) {
            initialize_grid();
            connect_grid();

            int vertical = 0, horizontal = 0;
            check_wrapping(&vertical, &horizontal);

            if (vertical) v_wrap_count++;
            if (horizontal) h_wrap_count++;
            if (vertical || horizontal) total_wrap++;
        }

        float rho = (float)occ / 100.0;
        fprintf(fp, "%d,%.3f,%.5f,%.5f,%.5f\n", L, rho,
            (float)v_wrap_count / samples,
            (float)h_wrap_count / samples,
            (float)total_wrap / samples);

        // Print progress every 10 steps
        if (occ % 10 == 0) {
            printf("Completed %.0f%% (ρ = %.2f)\n", (float)occ, rho);
        }
    }

    fclose(fp);
    printf("Simulation complete. Results saved to wrap_output.csv\n");

    // Open in Excel (Windows only)
    system("start excel wrap_output.csv");

    return 0;
}
