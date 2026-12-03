int FastLinearRecursion(Poly a, Poly c, ll k) {
  // a_n = sigma c_j * a_{n-j-1}, 0-based
  // O(d log d log k), |a| = |c| = d
  int d = sz(a), n = 1;
  if (k < d) return a[k];
  while (n <= 2 * d) n <<= 1;
  Poly q(d + 1, 1);
  for (int i = 0; i < d; ++i) q[i + 1] = sub(0, c[i]);
  Poly p = Mul(a, q, d);
  for (; k; k >>= 1) {
    p.resize(n), q.resize(n);
    ntt(p), ntt(q);
    for (int i = 0; i < n; ++i) p[i] = mul(p[i], q[i ^ (n >> 1)]);
    for (int i = 0; i < n / 2; ++i)
      q[i] = q[i + n / 2] = mul(q[i], q[i + n / 2]);
    ntt(p, true), ntt(q, true);
    for (int i = 0; i < d; ++i) p[i] = p[2 * i + (k & 1)];
    for (int i = 0; i <= d; ++i) q[i] = q[2 * i];
    p.resize(d), q.resize(d + 1);
  }
  return p[0];
}