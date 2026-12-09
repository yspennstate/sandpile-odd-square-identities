/* Shared routines: stabilization, identity and potential, Laplacian, burning tests.
 * Arrays are (n+2)x(n+2), index x*(n+2)+y, exterior ring = sink (value 0). */
#ifndef SANDPILE_CORE_H
#define SANDPILE_CORE_H
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef long long ll;
static void stabilize(int n, ll *h, ll *odo) {
  int W = n + 2, cap = W * W * 4 + 16, top = 0;
  int *st = malloc(sizeof(int) * cap);
  char *in = calloc(W * W, 1);
  for (int x = 1; x <= n; x++) for (int y = 1; y <= n; y++) {
    int i = x * W + y; if (h[i] >= 4) { st[top++] = i; in[i] = 1; } }
  int nb[4] = {-W, W, -1, 1};
  while (top) {
    int i = st[--top]; in[i] = 0;
    if (h[i] < 4) continue;
    ll k = h[i] / 4; h[i] -= 4 * k; if (odo) odo[i] += k;
    for (int t = 0; t < 4; t++) {
      int j = i + nb[t]; int x = j / W, y = j % W;
      if (x < 1 || x > n || y < 1 || y > n) continue;
      h[j] += k;
      if (h[j] >= 4 && !in[j]) { if (top >= cap) { fprintf(stderr, "stack\n"); exit(1);} st[top++] = j; in[j] = 1; }
    }
  }
  free(st); free(in);
}

/* identity e and potential u on the n-square (arrays of size (n+2)^2, exterior 0) */
static void identity(int n, ll *e, ll *u) {
  int W = n + 2, S = W * W;
  ll *h = calloc(S, sizeof(ll)), *odo = calloc(S, sizeof(ll));
  for (int x = 1; x <= n; x++) for (int y = 1; y <= n; y++) h[x * W + y] = 6;
  stabilize(n, h, NULL);
  for (int x = 1; x <= n; x++) for (int y = 1; y <= n; y++) h[x * W + y] = 6 - h[x * W + y];
  stabilize(n, h, NULL);
  memcpy(e, h, S * sizeof(ll));
  for (int i = 0; i < S; i++) h[i] = 2 * e[i];
  stabilize(n, h, odo);
  for (int i = 0; i < S; i++) {
    if (h[i] != e[i]) { fprintf(stderr, "stab(2e)!=e at n=%d\n", n); exit(1); }
    u[i] = -odo[i];
  }
  free(h); free(odo);
}

static ll lap(int n, const ll *u, int x, int y) {
  int W = n + 2;
  return u[(x - 1) * W + y] + u[(x + 1) * W + y] + u[x * W + y - 1] + u[x * W + y + 1] - 4 * u[x * W + y];
}

/* Dhar burning test in parallel waves; returns 1 if every site burns */
static int burns(int n, const ll *e) {
  int W = n + 2, left = n * n;
  char *alive = calloc(W * W, 1);
  for (int x = 1; x <= n; x++) for (int y = 1; y <= n; y++) alive[x * W + y] = 1;
  int *wave = malloc(sizeof(int) * n * n);
  for (;;) {
    int k = 0;
    for (int x = 1; x <= n; x++) for (int y = 1; y <= n; y++) {
      int i = x * W + y; if (!alive[i]) continue;
      int deg = alive[i - W] + alive[i + W] + alive[i - 1] + alive[i + 1];
      if (e[i] >= deg) wave[k++] = i;
    }
    if (!k) break;
    for (int t = 0; t < k; t++) alive[wave[t]] = 0;
    left -= k;
  }
  free(alive); free(wave);
  return left == 0;
}

/* path (with both ends joined to the sink) burning test for a word b[1..L] */
static int path_burns(int L, const ll *b) {
  char *alive = calloc(L + 2, 1); int left = L;
  for (int i = 1; i <= L; i++) alive[i] = 1;
  for (;;) {
    int k = 0; int *w = malloc(sizeof(int) * (L + 1));
    for (int i = 1; i <= L; i++) if (alive[i] && b[i] >= alive[i - 1] + alive[i + 1]) w[k++] = i;
    for (int t = 0; t < k; t++) alive[w[t]] = 0;
    left -= k; free(w);
    if (!k) break;
  }
  free(alive); return left == 0;
}

#endif
