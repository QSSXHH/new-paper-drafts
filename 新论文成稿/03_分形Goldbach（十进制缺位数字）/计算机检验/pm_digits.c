/* t14 (R1_review): N = p + m, p prime, m >= 1 with no decimal digit a0.
   usage: pm_digits LIM S0 NS
   (1) for each a0: count N in [3, LIM] with no representation, list the first ones, report the largest.
   (2) for N in [S0, S0+NS): exact r(N) and naive model
       M(N) = sum_{m in A, m < N, (N-m,10)=1} (10/4)/log(N-m);
       report min/mean/max of r/M, split by whether (N - a0, 10) = 1 (local-factor class). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static int ok(long long m, int a0) {
    if (m <= 0) return 0;
    while (m) { if (m % 10 == a0) return 0; m /= 10; }
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage\n"); return 1; }
    long long LIM = atoll(argv[1]), S0 = atoll(argv[2]);
    int NS = atoi(argv[3]);
    long long top = (LIM > S0 + NS) ? LIM : S0 + NS;
    unsigned char *comp = (unsigned char *)calloc((size_t)top + 1, 1);
    comp[0] = comp[1] = 1;
    for (long long i = 2; i * i <= top; i++)
        if (!comp[i]) for (long long j = i * i; j <= top; j += i) comp[j] = 1;
    long long *A = (long long *)malloc(sizeof(long long) * ((size_t)top + 10));
    for (int a0 = 0; a0 < 10; a0++) {
        long long na = 0;
        for (long long m = 1; m <= top; m++) if (ok(m, a0)) A[na++] = m;
        long long nex = 0, lastex = -1;
        for (long long N = 3; N <= LIM; N++) {
            int found = 0;
            for (long long i = 0; i < na && A[i] < N; i++)
                if (!comp[N - A[i]]) { found = 1; break; }
            if (!found) {
                nex++; lastex = N;
                if (nex <= 25) printf("a0=%d noRep N=%lld\n", a0, N);
            }
        }
        printf("a0=%d LIM=%lld #noRep=%lld largest=%lld\n", a0, LIM, nex, lastex);
        double mn[2] = {1e9, 1e9}, mx[2] = {0, 0}, sm[2] = {0, 0};
        long long cnt[2] = {0, 0};
        for (int s = 0; s < NS; s++) {
            long long N = S0 + s, r = 0;
            double M = 0.0;
            for (long long i = 0; i < na && A[i] < N; i++) {
                long long n = N - A[i];
                if (!comp[n]) r++;
                if (n >= 7 && (n % 2) && (n % 5)) M += 2.5 / log((double)n);
            }
            long long t = ((N - a0) % 10 + 10) % 10;
            int cls = ((t % 2) && (t % 5)) ? 1 : 0; /* 1: a0 is one of the 4 'good' last digits (kappa smaller) */
            double q = (M > 0) ? r / M : 0.0;
            if (q < mn[cls]) mn[cls] = q;
            if (q > mx[cls]) mx[cls] = q;
            sm[cls] += q; cnt[cls]++;
        }
        for (int c = 0; c < 2; c++)
            if (cnt[c])
                printf("a0=%d sample[%lld,+%d) class=%d n=%lld r/M min=%.4f mean=%.4f max=%.4f\n",
                       a0, S0, NS, c, cnt[c], mn[c], sm[c] / cnt[c], mx[c]);
        fflush(stdout);
    }
    return 0;
}
