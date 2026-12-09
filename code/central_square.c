/* Central square of the even and odd wired square identities.
 * Usage: central_square MMIN MMAX STEP
 * For the 2m-square (Kaiser's Q_m = {-m..m-1}^2, i = x-m-1) it prints
 *   r_m  = min{ i in 0..m-1 : h(i,0) > h(i,i) } (or m), h = u - q, q(i,j)=i(i+1)/2+j(j+1)/2,
 *          i.e. the index of Kaiser's Corollary 3.6 (h is constant on Q_{r_m});
 *   kE   = largest k with e = 2 on Q_k;
 * and for the (2m+1)-square with centred coordinates -m..m
 *   kO   = largest k such that on {|i|,|j|<=k}: e=2 off the axes, e=1 on the axes, e(0,0)=0. */
#include "sandpile_core.h"

int main(int argc, char **argv) {
  int mmin = atoi(argv[1]), mmax = atoi(argv[2]), step = argc > 3 ? atoi(argv[3]) : 1;
  printf("# m  r_m  kE  kO  (r_m-1)/m  kO>=r_m-1  h_const_on_Q_rm\n");
  for (int m = mmin; m <= mmax; m += step) {
    int ne = 2 * m, no = 2 * m + 1, We = ne + 2, Wo = no + 2;
    ll *eE = calloc(We * We, sizeof(ll)), *uE = calloc(We * We, sizeof(ll));
    ll *eO = calloc(Wo * Wo, sizeof(ll)), *uO = calloc(Wo * Wo, sizeof(ll));
    identity(ne, eE, uE); identity(no, eO, uO);
#define HE(i, j) (uE[((i) + m + 1) * We + (j) + m + 1] - (ll)(i) * ((i) + 1) / 2 - (ll)(j) * ((j) + 1) / 2)
    int r = m;
    for (int i = 0; i < m; i++) if (HE(i, 0) > HE(i, i)) { r = i; break; }
    int hconst = 1;
    for (int i = -r; i < r; i++) for (int j = -r; j < r; j++) if (HE(i, j) != HE(0, 0)) hconst = 0;
    int kE = 0;
    for (int k = 1; k <= m; k++) {
      int ok = 1;
      for (int i = -k; i < k && ok; i++) for (int j = -k; j < k; j++) if (eE[(i + m + 1) * We + j + m + 1] != 2) { ok = 0; break; }
      if (ok) kE = k; else break;
    }
    int kO = -1;
    for (int k = 0; k <= m; k++) {
      int ok = 1;
      for (int i = -k; i <= k && ok; i++) for (int j = -k; j <= k; j++) {
        ll want = (i == 0 && j == 0) ? 0 : ((i == 0 || j == 0) ? 1 : 2);
        if (eO[(i + m + 1) * Wo + j + m + 1] != want) { ok = 0; break; }
      }
      if (ok) kO = k; else break;
    }
    printf("%d %d %d %d %.4f %d %d\n", m, r, kE, kO, (double)(r - 1) / m, kO >= r - 1, hconst);
    fflush(stdout);
    free(eE); free(uE); free(eO); free(uO);
  }
  return 0;
}
