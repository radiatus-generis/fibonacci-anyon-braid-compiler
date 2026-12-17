// Copyright 2026 Demetrio Belenky (radiatus-generis)
// SPDX-License-Identifier: Apache-2.0
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <complex.h>

typedef struct {
    double q[4];      // SU(2) quaternion (up to sign canonicalized)
    uint64_t word;    // 2 bits per generator, up to 32 steps
    uint8_t len;
} Entry;

static double complex G[4][2][2];

void init_gens(const double *g_flat) {
    for (int k = 0; k < 4; k++) {
        for (int r = 0; r < 2; r++) {
            for (int c = 0; c < 2; c++) {
                int idx = (k * 4 + r * 2 + c) * 2;
                G[k][r][c] = g_flat[idx] + I * g_flat[idx + 1];
            }
        }
    }
}

static inline void mat_mul(const double complex A[2][2], const double complex B[2][2], double complex C[2][2]) {
    C[0][0] = A[0][0]*B[0][0] + A[0][1]*B[1][0];
    C[0][1] = A[0][0]*B[0][1] + A[0][1]*B[1][1];
    C[1][0] = A[1][0]*B[0][0] + A[1][1]*B[1][0];
    C[1][1] = A[1][0]*B[0][1] + A[1][1]*B[1][1];
}

static inline void su2_to_quat(const double complex U[2][2], double q[4]) {
    // Normalize determinant to 1
    double complex det = U[0][0]*U[1][1] - U[0][1]*U[1][0];
    double complex s = csqrt(det);
    double complex u00 = U[0][0] / s;
    double complex u01 = U[0][1] / s;
    q[0] = creal(u00);
    q[1] = -cimag(u01);
    q[2] = -creal(u01);
    q[3] = -cimag(u00);
    // Canonicalize sign so q and -q map identically
    for (int i = 0; i < 4; i++) {
        if (fabs(q[i]) > 1e-12) {
            if (q[i] < 0.0) {
                q[0] = -q[0]; q[1] = -q[1]; q[2] = -q[2]; q[3] = -q[3];
            }
            break;
        }
    }
}

static size_t write_idx;
static Entry *table;

static void dfs_build(int depth, int max_d, int last_g, uint64_t word, const double complex cur[2][2]) {
    if (depth == max_d) {
        su2_to_quat(cur, table[write_idx].q);
        table[write_idx].word = word;
        table[write_idx].len = (uint8_t)depth;
        write_idx++;
        return;
    }
    for (int g = 0; g < 4; g++) {
        if (last_g != -1 && (g ^ 1) == last_g) continue; // prune g * g^-1
        double complex nxt[2][2];
        mat_mul(cur, G[g], nxt);
        dfs_build(depth + 1, max_d, g, word | ((uint64_t)g << (2 * depth)), nxt);
    }
}

size_t build_table(int max_d, Entry *out_buf) {
    table = out_buf;
    write_idx = 0;
    double complex eye[2][2] = {{1.0, 0.0}, {0.0, 1.0}};
    for (int d = 0; d <= max_d; d++) {
        dfs_build(0, d, -1, 0ULL, eye);
    }
    return write_idx;
}
