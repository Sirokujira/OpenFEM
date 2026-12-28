# 導電性の B-H 曲線の積層板 (厚さ d、両面の H = I(t)/W) の 1 次元の拡散方程式を後退 Euler + Newton で解く。
# ソルバー (静磁場の過渡解析、M + transient + bh) と独立に書いた参照解。中央で A = 0 の半分だけを 1 次要素 n 個で解く
# (反対称なので正味の電流は自動的に 0)。平行平板線路の構造格子は同じ離散化になるので丸めまで一致する。
#   awk -v d=0.2e-3 -v n=10 -v sig=1e5 -v W=1e-3 -v T=0.011 -v ns=110 -v wave="0 0 0.001 0.5 ..." -v bh="100 0.5 1000 1 10000 1.2" -f lam_bh.awk
# 出力 : 1 行に 1 刻み "t 平均の B 平均の H"
function hb(b,   a, s, i) {		# H(B) と傾き dH (折れ線、最後は外挿)
	a = (b < 0 ? -b : b); s = (b < 0 ? -1 : 1)
	for (i = 1; (i < nb) && (a > B[i]); i++);
	DH = (H[i] - H[i - 1]) / (B[i] - B[i - 1])
	return s * (H[i - 1] + DH * (a - B[i - 1]))
}
function wv(t,   i) {
	for (i = 2; (i < nw) && (t > wt[i]); i++);
	return wf[i - 1] + (wf[i] - wf[i - 1]) * (t - wt[i - 1]) / (wt[i] - wt[i - 1])
}
BEGIN {
	m = split(bh, q, " "); nb = m / 2; B[0] = H[0] = 0
	for (i = 1; i <= nb; i++) { H[i] = q[2 * i - 1]; B[i] = q[2 * i] }
	m = split(wave, q, " "); nw = m / 2
	for (i = 1; i <= nw; i++) { wt[i] = q[2 * i - 1]; wf[i] = q[2 * i] }
	h = d / 2 / n; dt = T / ns
	for (i = 0; i <= n; i++) A[i] = O[i] = 0
	for (st = 1; st <= ns; st++) {
		hs = wv(st * dt) / W
		for (it = 1; it <= 100; it++) {
			for (i = 0; i <= n; i++) { D[i] = R[i] = U[i] = 0 }
			for (e = 1; e <= n; e++) {
				x = hb((A[e] - A[e - 1]) / h)
				a0 = (A[e - 1] - O[e - 1]) / dt; a1 = (A[e] - O[e]) / dt
				R[e - 1] -= -x + sig * h * (2 * a0 + a1) / 6
				R[e]     -= x + sig * h * (a0 + 2 * a1) / 6
				D[e - 1] += DH / h + sig * h / 3 / dt; D[e] += DH / h + sig * h / 3 / dt
				U[e - 1] = -DH / h + sig * h / 6 / dt		# (e-1, e) の成分
			}
			R[n] += hs
			# A[0] = 0 を除いた三重対角の消去
			r2 = 0
			for (i = 1; i <= n; i++) r2 += R[i] ^ 2
			if (sqrt(r2) < 1e-9 * 1000) break
			for (i = 2; i <= n; i++) { w = U[i - 1] / D[i - 1]; D[i] -= w * U[i - 1]; R[i] -= w * R[i - 1] }
			X[n] = R[n] / D[n]
			for (i = n - 1; i >= 1; i--) X[i] = (R[i] - U[i] * X[i + 1]) / D[i]
			for (i = 1; i <= n; i++) A[i] += X[i]
		}
		if (it > 100) { print "NG"; exit 1 }
		s = 0
		for (e = 1; e <= n; e++) { x = hb((A[e] - A[e - 1]) / h); s += (x < 0 ? -x : x) / n }
		s2 = 0
		for (e = 1; e <= n; e++) { x = (A[e] - A[e - 1]) / h; s2 += (x < 0 ? -x : x) / n }
		printf "%.10e %.10e %.10e\n", st * dt, s2, s
		for (i = 0; i <= n; i++) O[i] = A[i]
	}
}
