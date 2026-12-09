/* Exact checks for the even-to-odd parity theorem for wired square sandpile identities.
 * Usage: parity_check CMIN CMAX   (checks the 2c and 2c+1 squares for CMIN<=c<=CMAX)
 * Integer arithmetic only.  Identity = stab(6 - stab(6)) (all-6 = twice the maximal
 * stable configuration); potential u = -(odometer of stab(e+e)), so Delta u = e with
 * zero exterior values.  Output: one line per c, see header printed below. */
#include "sandpile_core.h"



int main(int argc, char **argv) {
  int cmin = argc > 1 ? atoi(argv[1]) : 1, cmax = argc > 2 ? atoi(argv[2]) : 30;
  printf("# c side_even  ok_lapE burnE ok_lapO burnO dup_equal  minA maxA #A0 #A2  minb maxb arm_zeros  d_nonneg colmax_center minM_at_c minM  path_burns  DM_equal DM_diff_sites DM_diff_grains  counts_exact  A0_initial_segment\n");
  for (int c = cmin; c <= cmax; c++) {
    int ne = 2 * c, no = 2 * c + 1, We = ne + 2, Wo = no + 2;
    ll *eE = calloc(We * We, sizeof(ll)), *uE = calloc(We * We, sizeof(ll));
    ll *eO = calloc(Wo * Wo, sizeof(ll)), *uO = calloc(Wo * Wo, sizeof(ll));
    identity(ne, eE, uE); identity(no, eO, uO);
    int okE = 1, okO = 1;
    for (int x = 1; x <= ne; x++) for (int y = 1; y <= ne; y++) if (lap(ne, uE, x, y) != eE[x * We + y]) okE = 0;
    for (int x = 1; x <= no; x++) for (int y = 1; y <= no; y++) if (lap(no, uO, x, y) != eO[x * Wo + y]) okO = 0;
    int bE = burns(ne, eE), bO = burns(no, eO);
    /* duplicated potential: pi(i)=i (i<=c), c (i=c+1), i-1 (i>=c+2); exterior 0 */
    int dup = 1;
    for (int i = 0; i <= no + 1; i++) for (int j = 0; j <= no + 1; j++) {
      int pi = i <= c ? i : (i == c + 1 ? c : i - 1);
      int pj = j <= c ? j : (j == c + 1 ? c : j - 1);
      if (uO[i * Wo + j] != uE[pi * We + pj]) dup = 0;
    }
    /* seam data along even row y=c */
    ll *A = calloc(ne + 2, sizeof(ll)), *b = calloc(ne + 2, sizeof(ll)), *M = calloc(ne + 2, sizeof(ll));
    ll minA = 99, maxA = -99, minb = 99, maxb = -99; int nA0 = 0, nA2 = 0, zeros = 0;
    for (int x = 1; x <= ne; x++) {
      A[x] = uE[x * We + c - 1] - uE[x * We + c];
      b[x] = uE[(x - 1) * We + c] + uE[(x + 1) * We + c] - 2 * uE[x * We + c];
    }
    for (int x = 1; x <= c; x++) {
      if (A[x] < minA) minA = A[x]; if (A[x] > maxA) maxA = A[x];
      if (b[x] < minb) minb = b[x]; if (b[x] > maxb) maxb = b[x];
      nA0 += A[x] == 0; nA2 += A[x] == 2; zeros += b[x] == 0;
      if (b[x] != eO[x * Wo + c + 1]) dup = 0;  /* arm heights = b */
    }
    if (eO[(c + 1) * Wo + c + 1] != 0) dup = 0;
    /* d = u - q(y), q(y)=y(y-2c-1); exterior traces d(0,y)=d(ne+1,y)=y(2c+1-y) */
    int dnn = 1, colc = 1;
    for (int x = 1; x <= ne; x++) {
      ll mx = -1;
      for (int y = 1; y <= ne; y++) {
        ll d = uE[x * We + y] - (ll)y * (y - 2 * c - 1);
        if (d < 0) dnn = 0; if (d > mx) mx = d;
      }
      M[x] = uE[x * We + c] - (ll)c * (c - 2 * c - 1);
      if (M[x] != mx) colc = 0;
    }
    ll minM = M[1]; int argmin_c = 1;
    for (int x = 1; x <= ne; x++) if (M[x] < minM) minM = M[x];
    if (M[c] != minM) argmin_c = 0;
    int pb = path_burns(ne, b);
    /* Dartois-Magnien prescription with l=l'=1: arms e_even(x,c)-1, center 0 */
    int dm_sites = 0; ll dm_grains = 0;
    for (int x = 1; x <= c; x++) { ll pres = eE[x * We + c] - 1; ll diff = eO[x * Wo + c + 1] - pres;
      if (diff) dm_sites += 4; dm_grains += 4 * diff; }
    /* are the zeros of A_1..A_c an initial segment (outer end)? */
    int init = 1, seen_nonzero = 0;
    for (int x = 1; x <= c; x++) { if (A[x] != 0) seen_nonzero = 1; else if (seen_nonzero) init = 0; }
    /* exact count identity: N_j(odd)=N_j(even)+4#{b=j}+[j=0] */
    int cnt_ok = 1;
    for (int j = 0; j <= 3; j++) {
      ll NE = 0, NO = 0, NB = 0;
      for (int x = 1; x <= ne; x++) for (int y = 1; y <= ne; y++) NE += eE[x * We + y] == j;
      for (int x = 1; x <= no; x++) for (int y = 1; y <= no; y++) NO += eO[x * Wo + y] == j;
      for (int x = 1; x <= c; x++) NB += b[x] == j;
      if (NO != NE + 4 * NB + (j == 0)) cnt_ok = 0;
    }
    printf("%d %d  %d %d %d %d %d  %lld %lld %d %d  %lld %lld %d  %d %d %d %lld  %d  %d %d %lld  %d  %d\n",
           c, ne, okE, bE, okO, bO, dup, minA, maxA, nA0, nA2, minb, maxb, zeros, dnn, colc, argmin_c, minM, pb,
           dm_sites == 0, dm_sites, dm_grains, cnt_ok, init);
    fflush(stdout);
    free(eE); free(uE); free(eO); free(uO); free(A); free(b); free(M);
  }
  return 0;
}
