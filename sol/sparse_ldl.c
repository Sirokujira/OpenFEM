/*
sparse_ldl.c

疎行列の直接解法 (近似最小次数の並べ替え + マルチフロンタル LDL^T)。

1. 近似最小次数 (Amestoy・Davis・Duff の商グラフの方法) で充填の少ない順を作り、
2. 消去木から列の構造が同じ列を束ねた「スーパーノード」を作り、
3. スーパーノードごとの密な小行列 (フロント) の中で L D L^T に分解して、残りを親のフロントに足し込む。
計算のほとんどが密な行列の積になるので速く、行ごとに独立なので OpenMP で並列にできる
(**各要素の演算の順はスレッド数に依らないので、答えはスレッド数を変えてもビット単位で同じ**)。

ピボット選択はしない。固定した未知数 (fix) は行も列も落とす (恒等行)。
A の値は変えない。実対称は A、複素対称は K + jω M (共役は取らない)。

並べ替えも構造も整数だけの計算なので OS に依らず決まる。**並べ替えの誤りは答えを変えず遅くなるだけ**なので、
非零の数を assert する (rlc_check.sh の [direct])。
*/

#include "fem.h"
#include "fem_prototype.h"

// フロントの中で一度に消去する列の数と、更新するときの列の区切り (キャッシュに入る大きさ)
#define NBLK 48
#define NTILE 256
// 1 つのスレッドがまとめて更新する行の数
#define NROWS 16


/*
近似最小次数の並べ替え (商グラフ)。

消去した変数 p は「要素」になり、まだ残っている隣の変数の一覧 L_p を持つ。変数 i は隣の要素の一覧 E_i と、
要素に含まれない元の隣の変数の一覧 A_i を持つ (どちらも元の隣接の置き場所に収まる)。
- 次数は上界で近似する : d_i = |A_i| + |L_p \ i| + Σ_e |L_e \ L_p|
- 同じ隣を持つ変数は 1 つの変数 (重み nv) に束ねる (高次の要素の内部の自由度がまとまる)
- L_e ⊆ L_p になった要素は p に吸収する
xadj / adj は対角を除いた対称な隣接 (壊される)。order[k] = k 番目に消去する変数
*/
static void amd_order(int n, const int64_t *xadj, int32_t *adj, int32_t *order)
{
	const size_t nz = (size_t)((n > 0) ? n : 1);
	int32_t *elen = (int32_t *)calloc(nz, sizeof(int32_t));		// E_i の長さ (一覧の先頭に置く)
	int32_t *len = (int32_t *)malloc(nz * sizeof(int32_t));		// E_i と A_i の合計の長さ
	int32_t *nv = (int32_t *)malloc(nz * sizeof(int32_t));		// 重み (0 = 束ねられたか消去済み)
	int32_t *deg = (int32_t *)malloc(nz * sizeof(int32_t));		// 変数 : 近似の次数、要素 : |L_e|
	int32_t *next = (int32_t *)malloc(nz * sizeof(int32_t));	// 次数ごとの双方向の一覧
	int32_t *prev = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *head = (int32_t *)malloc((nz + 1) * sizeof(int32_t));
	int32_t *mem = (int32_t *)malloc(nz * sizeof(int32_t));		// 束ねた変数の鎖
	int32_t *tail = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *w = (int32_t *)malloc(nz * sizeof(int32_t));		// |L_e \ L_p|
	int64_t *ws = (int64_t *)calloc(nz, sizeof(int64_t));		// w がどの回の値か
	int64_t *mk = (int64_t *)calloc(nz, sizeof(int64_t));		// L_p の印
	int64_t *mc = (int64_t *)calloc(nz, sizeof(int64_t));		// 比較の印
	int32_t *hh = (int32_t *)malloc(nz * sizeof(int32_t));		// ハッシュの表
	int32_t *hn = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *hv = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t **el = (int32_t **)calloc(nz, sizeof(int32_t *));	// 要素の変数の一覧 (NULL = 要素でない)
	int32_t *eln = (int32_t *)calloc(nz, sizeof(int32_t));
	int32_t *lp = (int32_t *)malloc(nz * sizeof(int32_t));

	for (int i = 0; i < n; i++) head[i] = hh[i] = -1;
	head[n] = -1;
	for (int i = n - 1; i >= 0; i--) {
		len[i] = (int32_t)(xadj[i + 1] - xadj[i]);
		nv[i] = 1;
		deg[i] = len[i];
		mem[i] = -1;
		tail[i] = i;
		const int d = deg[i];
		next[i] = head[d];
		prev[i] = -1;
		if (head[d] >= 0) prev[head[d]] = i;
		head[d] = i;
	}

	int nk = 0, nleft = n, dmin = 0;
	int64_t tag = 0, ctag = 0;
	while (nleft > 0) {
		while (head[dmin] < 0) dmin++;
		const int p = head[dmin];
		head[dmin] = next[p];
		if (next[p] >= 0) prev[next[p]] = -1;

		// L_p = A_p ∪ (隣の要素の変数) \ p。隣の要素は p に吸収する
		tag++;
		mk[p] = tag;
		int nlp = 0, wlp = 0;
		for (int a = 0; a < len[p]; a++) {
			const int c = adj[xadj[p] + a];
			const int32_t *v = &adj[xadj[p] + a];
			int m = 1;
			if (a < elen[p]) {
				if (el[c] == NULL) continue;
				v = el[c];
				m = eln[c];
			}
			for (int b = 0; b < m; b++) {
				const int i = v[b];
				if ((nv[i] == 0) || (mk[i] == tag)) continue;
				mk[i] = tag;
				lp[nlp++] = i;
				wlp += nv[i];
				// 次数の一覧から外す (あとで入れ直す)
				if (prev[i] >= 0) next[prev[i]] = next[i];
				else head[deg[i]] = next[i];
				if (next[i] >= 0) prev[next[i]] = prev[i];
			}
			if (a < elen[p]) {
				free(el[c]);
				el[c] = NULL;
			}
		}
		nleft -= nv[p];

		// |L_e \ L_p| を、L_p の変数が隣り合う要素だけ数える
		for (int a = 0; a < nlp; a++) {
			const int i = lp[a];
			for (int b = 0; b < elen[i]; b++) {
				const int e = adj[xadj[i] + b];
				if (el[e] == NULL) continue;
				if (ws[e] != tag) {
					ws[e] = tag;
					w[e] = deg[e];
				}
				w[e] -= nv[i];
			}
		}

		// 一覧の整理と次数の更新
		for (int a = 0; a < nlp; a++) {
			const int i = lp[a];
			int32_t *q = &adj[xadj[i]];
			int k = 0, d = 0;
			uint32_t h = (uint32_t)p;
			for (int b = 0; b < elen[i]; b++) {
				const int e = q[b];
				if (el[e] == NULL) continue;
				if (w[e] == 0) {
					free(el[e]);				// L_e ⊆ L_p : 吸収する
					el[e] = NULL;
					continue;
				}
				q[k++] = e;
				d += w[e];
				h += (uint32_t)e;
			}
			const int ne = k;
			for (int b = elen[i]; b < len[i]; b++) {
				const int j = q[b];
				if ((nv[j] == 0) || (mk[j] == tag)) continue;	// 要素 p が覆う辺は要らない
				q[k++] = j;
				d += nv[j];
				h += (uint32_t)j;
			}
			if (k == 0) {
				// p のほかに隣が無い : p と同時に消去する
				mem[tail[p]] = i;
				tail[p] = tail[i];
				nleft -= nv[i];
				wlp -= nv[i];
				nv[i] = 0;
				continue;
			}
			// 要素 p を E_i の最後に入れる (1 つ以上減っているので必ず入る)
			q[k] = q[ne];
			q[ne] = p;
			elen[i] = ne + 1;
			len[i] = k + 1;
			if (d < deg[i]) deg[i] = (int32_t)d;		// 前の次数も上界。|L_p \ i| はあとで足す
			hv[i] = (int32_t)(h % (uint32_t)n);
			hn[i] = hh[hv[i]];
			hh[hv[i]] = i;
		}

		// 同じ隣を持つ変数を束ねる (ハッシュの同じものだけ比べる)
		for (int a = 0; a < nlp; a++) {
			int i = lp[a];
			if (nv[i] == 0) continue;
			const int h0 = hv[i];
			i = hh[h0];
			hh[h0] = -1;
			for (; i >= 0; i = hn[i]) {
				if (nv[i] == 0) continue;
				int marked = 0;
				for (int j = hn[i]; j >= 0; j = hn[j]) {
					if ((nv[j] == 0) || (len[j] != len[i]) || (elen[j] != elen[i])) continue;
					if (!marked) {
						ctag++;
						for (int b = 0; b < len[i]; b++) mc[adj[xadj[i] + b]] = ctag;
						marked = 1;
					}
					int same = 1;
					for (int b = 0; (b < len[j]) && same; b++) same = (mc[adj[xadj[j] + b]] == ctag);
					if (!same) continue;
					mem[tail[i]] = j;
					tail[i] = tail[j];
					nv[i] += nv[j];
					nv[j] = 0;
				}
			}
		}

		// 要素 p を作り、残った変数を次数の一覧に戻す
		int m = 0;
		for (int a = 0; a < nlp; a++) {
			const int i = lp[a];
			if (nv[i] == 0) continue;
			lp[m++] = i;
			int64_t d = (int64_t)deg[i] + (wlp - nv[i]);
			if (d > (nleft - nv[i])) d = nleft - nv[i];
			if (d < 0) d = 0;
			deg[i] = (int32_t)d;
			prev[i] = -1;
			next[i] = head[d];
			if (head[d] >= 0) prev[head[d]] = i;
			head[d] = i;
			if (d < dmin) dmin = (int)d;
		}
		if (m > 0) {
			el[p] = (int32_t *)malloc((size_t)m * sizeof(int32_t));
			memcpy(el[p], lp, (size_t)m * sizeof(int32_t));
			eln[p] = m;
			deg[p] = wlp;
		}
		nv[p] = 0;
		for (int i = p; i >= 0; i = mem[i]) order[nk++] = i;
	}

	for (int i = 0; i < n; i++) free(el[i]);
	free(elen); free(len); free(nv); free(deg); free(next); free(prev); free(head); free(mem); free(tail);
	free(w); free(ws); free(mk); free(mc); free(hh); free(hn); free(hv); free(el); free(eln); free(lp);
}


static int cmp_int32(const void *a, const void *b)
{
	const int32_t x = *(const int32_t *)a, y = *(const int32_t *)b;
	return (x > y) - (x < y);
}


/*
並べ替えと分解の形を作る (値は見ない)。S->flops が分解の積和の回数 x 2、S->nnz が L の要素の数 (束ねて増えた 0 を含む)、
S->peak が分解の途中のフロントの置き場所の最大 (要素の数)
*/
void sldl_analyze(sldl_t *S, const crs_t *A, const unsigned char *fix)
{
	memset(S, 0, sizeof(sldl_t));
	const int n = (int)A->n;
	int32_t *ip = (int32_t *)malloc(((size_t)n + 1) * sizeof(int32_t));
	int nf = 0;
	for (int i = 0; i < n; i++) ip[i] = ((fix != NULL) && fix[i]) ? -1 : nf++;
	const size_t nz = (size_t)nf + 1;
	int32_t *node = (int32_t *)malloc(nz * sizeof(int32_t));
	for (int i = 0; i < n; i++) if (ip[i] >= 0) node[ip[i]] = (int32_t)i;

	// 固定していない未知数どうしの隣接 (対角を除く)
	int64_t *xadj = (int64_t *)malloc(nz * sizeof(int64_t));
	xadj[0] = 0;
	for (int k = 0; k < nf; k++) {
		const int r = node[k];
		int64_t m = 0;
		for (int64_t p = A->rowptr[r]; p < A->rowptr[r + 1]; p++) {
			const int c = ip[A->col[p]];
			if ((c >= 0) && (c != k)) m++;
		}
		xadj[k + 1] = xadj[k] + m;
	}
	int32_t *adj = (int32_t *)malloc(((size_t)xadj[nf] + 1) * sizeof(int32_t));
	for (int k = 0; k < nf; k++) {
		const int r = node[k];
		int64_t m = xadj[k];
		for (int64_t p = A->rowptr[r]; p < A->rowptr[r + 1]; p++) {
			const int c = ip[A->col[p]];
			if ((c >= 0) && (c != k)) adj[m++] = (int32_t)c;
		}
	}
	int32_t *ord = (int32_t *)malloc(nz * sizeof(int32_t));
	amd_order(nf, xadj, adj, ord);
	free(xadj); free(adj);

	// 消去木 (Liu の方法、経路の圧縮つき)
	int32_t *perm = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *par = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *anc = (int32_t *)malloc(nz * sizeof(int32_t));
	for (int i = 0; i < n; i++) ip[i] = -1;
	for (int k = 0; k < nf; k++) {
		perm[k] = node[ord[k]];
		ip[perm[k]] = (int32_t)k;
	}
	for (int k = 0; k < nf; k++) {
		par[k] = anc[k] = -1;
		const int r = perm[k];
		for (int64_t p = A->rowptr[r]; p < A->rowptr[r + 1]; p++) {
			int c = ip[A->col[p]];
			while ((c >= 0) && (c < k)) {
				const int t = anc[c];
				anc[c] = (int32_t)k;
				if (t < 0) par[c] = (int32_t)k;
				c = t;
			}
		}
	}

	// 子を先にたどる順 (postorder) に付け替える。親の番号は必ず子より大きいまま
	int32_t *fch = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *sib = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *stk = (int32_t *)malloc(nz * sizeof(int32_t));
	int32_t *pos = (int32_t *)malloc(nz * sizeof(int32_t));
	for (int k = 0; k < nf; k++) fch[k] = -1;
	int root = -1;
	for (int k = nf - 1; k >= 0; k--) {
		if (par[k] < 0) { sib[k] = (int32_t)root; root = k; }
		else { sib[k] = fch[par[k]]; fch[par[k]] = (int32_t)k; }
	}
	int np = 0;
	for (int r = root; r >= 0; r = sib[r]) {
		int top = 0;
		stk[top++] = (int32_t)r;
		while (top > 0) {
			const int k = stk[top - 1];
			if (fch[k] >= 0) {
				stk[top++] = fch[k];
				fch[k] = sib[fch[k]];
			}
			else {
				pos[k] = (int32_t)np++;
				top--;
			}
		}
	}
	for (int k = 0; k < nf; k++) {
		ord[pos[k]] = perm[k];
		anc[pos[k]] = (par[k] >= 0) ? pos[par[k]] : -1;
	}
	for (int k = 0; k < nf; k++) {
		perm[k] = ord[k];
		par[k] = anc[k];
		ip[perm[k]] = (int32_t)k;
	}

	// 列ごとの非零の数 (対角を含む) : 行 k の非零は消去木の部分木
	int32_t *cnt = ord;
	for (int k = 0; k < nf; k++) {
		cnt[k] = 1;
		anc[k] = (int32_t)k;			// 最後に通った行
		const int r = perm[k];
		for (int64_t p = A->rowptr[r]; p < A->rowptr[r + 1]; p++) {
			int c = ip[A->col[p]];
			while ((c >= 0) && (c < k) && (anc[c] != k)) {
				anc[c] = (int32_t)k;
				cnt[c]++;
				c = par[c];
			}
		}
	}
	for (int k = 0; k < nf; k++) S->flops += (double)cnt[k] * cnt[k];

	/*
	スーパーノード : 構造の同じ列を束ねてから、最後の子との間で増える 0 が少なければさらに束ねる (小さいフロントが減って
	速くなる)。sfirst は束の最初の列、sm はフロントの大きさ、sz は束ねて増えた 0 の数
	*/
	int32_t *sfirst = (int32_t *)malloc((nz + 1) * sizeof(int32_t));
	int32_t *sm = fch;
	double *sz = (double *)malloc(nz * sizeof(double));
	int ns = 0;
	for (int k = 0; k < nf; ) {
		int e = k + 1;
		while ((e < nf) && (par[e - 1] == e) && (cnt[e - 1] == (cnt[e] + 1))) e++;
		int f = k, m = cnt[k];
		double z = 0;
		while (ns > 0) {
			const int f0 = sfirst[ns - 1];
			const int q = par[f - 1];
			if ((q < f) || (q >= e)) break;		// 直前の束の親がこの束でない
			const int w0 = f - f0, w1 = e - f0;
			const double z1 = z + sz[ns - 1] + ((double)w0 * ((w0 + m) - sm[ns - 1]));
			const double r = z1 / ((double)w1 * (w0 + m));
			if ((w1 > 4) && !((w1 <= 16) && (r < 0.5)) && !((w1 <= 48) && (r < 0.1)) && (r >= 0.05)) break;
			f = f0;
			m += w0;
			z = z1;
			ns--;
		}
		sfirst[ns] = (int32_t)f;
		sm[ns] = (int32_t)m;
		sz[ns] = z;
		ns++;
		k = e;
	}
	sfirst[ns] = (int32_t)nf;
	free(sz);

	// 束ごとの対角より下の行 (昇順) と親
	int32_t *spar = (int32_t *)malloc(((size_t)ns + 1) * sizeof(int32_t));
	int32_t *sch = (int32_t *)malloc(((size_t)ns + 1) * sizeof(int32_t));
	int32_t *ssib = (int32_t *)malloc(((size_t)ns + 1) * sizeof(int32_t));
	int64_t *rp = (int64_t *)malloc(((size_t)ns + 1) * sizeof(int64_t));
	int64_t *lp = (int64_t *)malloc(((size_t)ns + 1) * sizeof(int64_t));
	rp[0] = lp[0] = 0;
	for (int s = 0; s < ns; s++) {
		const int64_t w = sfirst[s + 1] - sfirst[s], r = cnt[sfirst[s + 1] - 1] - 1;
		rp[s + 1] = rp[s] + r;
		lp[s + 1] = lp[s] + (w * (w + r));
		sch[s] = -1;
	}
	int32_t *ri = (int32_t *)malloc(((size_t)rp[ns] + 1) * sizeof(int32_t));
	int32_t *scol = stk;				// 列 -> 束
	for (int s = 0; s < ns; s++) for (int k = sfirst[s]; k < sfirst[s + 1]; k++) scol[k] = (int32_t)s;
	for (int k = 0; k < nf; k++) anc[k] = -1;
	double live = 0;
	for (int s = 0; s < ns; s++) {
		const int e = sfirst[s + 1];
		int64_t m = rp[s];
		for (int k = sfirst[s]; k < e; k++) {
			const int r = perm[k];
			for (int64_t p = A->rowptr[r]; p < A->rowptr[r + 1]; p++) {
				const int c = ip[A->col[p]];
				if ((c >= e) && (anc[c] != s)) { anc[c] = (int32_t)s; ri[m++] = (int32_t)c; }
			}
		}
		double freed = 0;
		for (int t = sch[s]; t >= 0; t = ssib[t]) {
			for (int64_t a = rp[t]; a < rp[t + 1]; a++) {
				const int c = ri[a];
				if ((c >= e) && (anc[c] != s)) { anc[c] = (int32_t)s; ri[m++] = (int32_t)c; }
			}
			const double r = (double)(rp[t + 1] - rp[t]);
			freed += r * (r + 1) / 2;
		}
		qsort(&ri[rp[s]], (size_t)(m - rp[s]), sizeof(int32_t), cmp_int32);
		const double r = (double)(m - rp[s]);
		live += r * (r + 1) / 2;
		if (live > S->peak) S->peak = live;
		live -= freed;
		spar[s] = (m > rp[s]) ? scol[ri[rp[s]]] : -1;
		if (spar[s] >= 0) { ssib[s] = sch[spar[s]]; sch[spar[s]] = (int32_t)s; }
	}

	free(node); free(par); free(anc); free(fch); free(sib); free(stk); free(pos); free(cnt);
	S->n = n;
	S->nf = nf;
	S->perm = perm;
	S->ip = ip;
	S->ns = ns;
	S->sfirst = sfirst;
	S->sch = sch;
	S->ssib = ssib;
	S->rp = rp;
	S->ri = ri;
	S->lp = lp;
	S->nnz = lp[ns];
	free(spar);
}


void sldl_free(sldl_t *S)
{
	free(S->perm); free(S->ip); free(S->sfirst); free(S->sch); free(S->ssib); free(S->rp); free(S->ri); free(S->lp);
	free(S->Lr); free(S->Li); free(S->dr); free(S->di);
	memset(S, 0, sizeof(sldl_t));
}


// c[j] -= Σ_k l[k] W[k][j] (j0 <= j < j1)。4 列ずつまとめる (ベクトル化できる形)
static void upd_r(double *c, const double *l, const double *W, int ldw, int nk, int j0, int j1)
{
	int k = 0;
	for (; k + 4 <= nk; k += 4) {
		const double a0 = l[k], a1 = l[k + 1], a2 = l[k + 2], a3 = l[k + 3];
		const double *w0 = &W[(size_t)k * ldw], *w1 = w0 + ldw, *w2 = w1 + ldw, *w3 = w2 + ldw;
		for (int j = j0; j < j1; j++) {
			c[j] -= (a0 * w0[j]) + (a1 * w1[j]) + (a2 * w2[j]) + (a3 * w3[j]);
		}
	}
	for (; k < nk; k++) {
		const double a0 = l[k];
		const double *w0 = &W[(size_t)k * ldw];
		for (int j = j0; j < j1; j++) c[j] -= a0 * w0[j];
	}
}


// 複素数の版 (共役は取らない)
static void upd_c(double *cr, double *ci, const double *lr, const double *li,
	const double *Wr, const double *Wi, int ldw, int nk, int j0, int j1)
{
	int k = 0;
	for (; k + 2 <= nk; k += 2) {
		const double ar = lr[k], ai = li[k], br = lr[k + 1], bi = li[k + 1];
		const double *ur = &Wr[(size_t)k * ldw], *ui = &Wi[(size_t)k * ldw];
		const double *vr = ur + ldw, *vi = ui + ldw;
		for (int j = j0; j < j1; j++) {
			cr[j] -= ((ar * ur[j]) - (ai * ui[j])) + ((br * vr[j]) - (bi * vi[j]));
			ci[j] -= ((ar * ui[j]) + (ai * ur[j])) + ((br * vi[j]) + (bi * vr[j]));
		}
	}
	for (; k < nk; k++) {
		const double ar = lr[k], ai = li[k];
		const double *ur = &Wr[(size_t)k * ldw], *ui = &Wi[(size_t)k * ldw];
		for (int j = j0; j < j1; j++) {
			cr[j] -= (ar * ur[j]) - (ai * ui[j]);
			ci[j] -= (ar * ui[j]) + (ai * ur[j]);
		}
	}
}


/*
1 つのフロントの分解。P (m x w、行優先) は消去する列、U (r = m - w、下三角を行ごとに詰めたもの) は親に渡す残り。
W は NBLK x m の作業配列 (L D の転置)。戻り値は 0、または 1 + 壊れたピボットの列
*/
static int front_factor(int m, int w, double *Pr, double *Pi, double *Ur, double *Ui,
	double *dr, double *di, double *Wr, double *Wi, int posdef)
{
	const int cplx = (Pi != NULL);
	double Tr[NBLK * NBLK], Ti[NBLK * NBLK];		// 対角ブロックの L の転置

	for (int k0 = 0; k0 < w; k0 += NBLK) {
		const int k1 = (k0 + NBLK < w) ? k0 + NBLK : w;
		const int nb = k1 - k0;

		// 対角ブロックの L D L^T
		for (int i = k0; i < k1; i++) {
			double *pr = &Pr[((size_t)i * w) + k0], *pi = cplx ? &Pi[((size_t)i * w) + k0] : NULL;
			const int ii = i - k0;
			for (int j = 0; j < ii; j++) {
				// pr[j] はここで t = L_ij D_j。残りの列から引いてから D で割る
				const double *tr = &Tr[j * NBLK], *ti = &Ti[j * NBLK];
				if (!cplx) {
					const double x = pr[j];
					const double l = x / dr[k0 + j];
					for (int s = j + 1; s < ii; s++) pr[s] -= x * tr[s];
					pr[ii] -= x * l;
					pr[j] = l;
				}
				else {
					const double xr = pr[j], xi = pi[j];
					const double er = dr[k0 + j], ei = di[k0 + j], e2 = (er * er) + (ei * ei);
					const double lr = ((xr * er) + (xi * ei)) / e2, li = ((xi * er) - (xr * ei)) / e2;
					for (int s = j + 1; s < ii; s++) {
						pr[s] -= (xr * tr[s]) - (xi * ti[s]);
						pi[s] -= (xr * ti[s]) + (xi * tr[s]);
					}
					pr[ii] -= (xr * lr) - (xi * li);
					pi[ii] -= (xr * li) + (xi * lr);
					pr[j] = lr;
					pi[j] = li;
				}
			}
			dr[i] = pr[ii];
			if (cplx) di[i] = pi[ii];
			if (posdef ? !(dr[i] > 0) : ((dr[i] == 0) && (!cplx || (di[i] == 0)))) return 1 + i;
			for (int j = 0; j < ii; j++) {
				Tr[(j * NBLK) + ii] = pr[j];
				if (cplx) Ti[(j * NBLK) + ii] = pi[j];
			}
		}

		// 下の行の L と、残りの更新に使う W = (L D)^T
		const int big = ((double)(m - k1) * (m - k1) * nb > 2e5);
		int i;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) if (big)
#endif
		for (i = k1; i < m; i++) {
			double *pr = &Pr[((size_t)i * w) + k0], *pi = cplx ? &Pi[((size_t)i * w) + k0] : NULL;
			for (int j = 0; j < nb; j++) {
				const double *tr = &Tr[j * NBLK], *ti = &Ti[j * NBLK];
				if (!cplx) {
					const double x = pr[j];
					for (int s = j + 1; s < nb; s++) pr[s] -= x * tr[s];
					Wr[((size_t)j * m) + i] = x;
					pr[j] = x / dr[k0 + j];
				}
				else {
					const double xr = pr[j], xi = pi[j];
					const double er = dr[k0 + j], ei = di[k0 + j], e2 = (er * er) + (ei * ei);
					for (int s = j + 1; s < nb; s++) {
						pr[s] -= (xr * tr[s]) - (xi * ti[s]);
						pi[s] -= (xr * ti[s]) + (xi * tr[s]);
					}
					Wr[((size_t)j * m) + i] = xr;
					Wi[((size_t)j * m) + i] = xi;
					pr[j] = ((xr * er) + (xi * ei)) / e2;
					pi[j] = ((xi * er) - (xr * ei)) / e2;
				}
			}
		}

		// 残りの更新 C -= L W (下三角だけ)。列 j < w は P の中、それより右は U の中
		const int nc = (m - k1 + NROWS - 1) / NROWS;
		int c;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) if (big)
#endif
		for (c = nc - 1; c >= 0; c--) {
			const int i0 = k1 + (c * NROWS), i1 = (i0 + NROWS < m) ? i0 + NROWS : m;
			for (int t0 = k1; t0 < i1; t0 += NTILE) {
				for (int r = i0; r < i1; r++) {
					const int t1 = (t0 + NTILE < r + 1) ? t0 + NTILE : r + 1;
					const double *lr = &Pr[((size_t)r * w) + k0], *li = cplx ? &Pi[((size_t)r * w) + k0] : NULL;
					const int a1 = (t1 < w) ? t1 : w;
					if (t0 < a1) {
						if (cplx) upd_c(&Pr[(size_t)r * w], &Pi[(size_t)r * w], lr, li, Wr, Wi, m, nb, t0, a1);
						else upd_r(&Pr[(size_t)r * w], lr, Wr, m, nb, t0, a1);
					}
					const int b0 = (t0 > w) ? t0 : w;
					if (b0 < t1) {
						const size_t u = (size_t)(r - w) * (size_t)(r - w + 1) / 2;
						if (cplx) upd_c(&Ur[u], &Ui[u], lr, li, &Wr[w], &Wi[w], m, nb, b0 - w, t1 - w);
						else upd_r(&Ur[u], lr, &Wr[w], m, nb, b0 - w, t1 - w);
					}
				}
			}
		}
	}

	return 0;
}


/*
分解。M == NULL なら実対称正定値の K、そうでなければ複素対称の K + jω M。
戻り値 0、1 + 壊れたピボットの番号 (値は S->dr / di)、-1 (メモリ不足)。pmin = ピボットの桁落ち min |d_i| / |a_ii|
*/
int sldl_factor(sldl_t *S, const crs_t *K, const crs_t *M, double omega, double *pmin)
{
	const int ns = S->ns, cplx = (M != NULL);
	const size_t nl = (size_t)S->nnz + 1, nz = (size_t)S->nf + 1;
	int mmax = 1;
	for (int s = 0; s < ns; s++) {
		const int m = (int)((S->sfirst[s + 1] - S->sfirst[s]) + (S->rp[s + 1] - S->rp[s]));
		if (m > mmax) mmax = m;
	}
	S->Lr = (double *)try_calloc(nl, sizeof(double));
	S->Li = cplx ? (double *)try_calloc(nl, sizeof(double)) : NULL;
	S->dr = (double *)try_calloc(nz, sizeof(double));
	S->di = cplx ? (double *)try_calloc(nz, sizeof(double)) : NULL;
	double *Wr = (double *)try_malloc((size_t)NBLK * mmax * sizeof(double));
	double *Wi = cplx ? (double *)try_malloc((size_t)NBLK * mmax * sizeof(double)) : NULL;
	double *a0 = (double *)try_calloc(nz, sizeof(double));
	int32_t *map = (int32_t *)try_malloc(nz * sizeof(int32_t));
	double **Ur = (double **)try_calloc((size_t)ns + 1, sizeof(double *));
	double **Ui = (double **)try_calloc((size_t)ns + 1, sizeof(double *));
	int ierr = 0;
	if ((S->Lr == NULL) || (S->dr == NULL) || (Wr == NULL) || (a0 == NULL) || (map == NULL) || (Ur == NULL) || (Ui == NULL)
	 || (cplx && ((S->Li == NULL) || (S->di == NULL) || (Wi == NULL)))) ierr = -1;

	double pm = 1;
	for (int s = 0; (s < ns) && !ierr; s++) {
		const int f = S->sfirst[s], w = S->sfirst[s + 1] - f;
		const int32_t *ri = &S->ri[S->rp[s]];
		const int r = (int)(S->rp[s + 1] - S->rp[s]), m = w + r;
		double *Pr = &S->Lr[S->lp[s]], *Pi = cplx ? &S->Li[S->lp[s]] : NULL;
		if (r > 0) {
			const size_t nu = (size_t)r * ((size_t)r + 1) / 2;
			Ur[s] = (double *)try_calloc(nu, sizeof(double));
			if (cplx) Ui[s] = (double *)try_calloc(nu, sizeof(double));
			if ((Ur[s] == NULL) || (cplx && (Ui[s] == NULL))) { ierr = -1; break; }
		}
		for (int a = 0; a < w; a++) map[f + a] = (int32_t)a;
		for (int a = 0; a < r; a++) map[ri[a]] = (int32_t)(w + a);

		// 元の行列 (対称なので、列 k の代わりに行 k を読む)
		for (int a = 0; a < w; a++) {
			const int q = S->perm[f + a];
			for (int64_t p = K->rowptr[q]; p < K->rowptr[q + 1]; p++) {
				const int c = S->ip[K->col[p]];
				if (c < f + a) continue;
				const size_t t = ((size_t)map[c] * w) + a;
				Pr[t] += K->val[p];
				if (cplx) Pi[t] += omega * M->val[p];
			}
			const size_t t = ((size_t)a * w) + a;
			a0[f + a] = cplx ? sqrt((Pr[t] * Pr[t]) + (Pi[t] * Pi[t])) : fabs(Pr[t]);
		}

		// 子のフロントの残りを足し込む
		for (int t = S->sch[s]; t >= 0; t = S->ssib[t]) {
			const int32_t *rt = &S->ri[S->rp[t]];
			const int nt = (int)(S->rp[t + 1] - S->rp[t]);
			for (int part = 0; part < (cplx ? 2 : 1); part++) {
				const double *C = part ? Ui[t] : Ur[t];
				double *P = part ? Pi : Pr, *U = part ? Ui[s] : Ur[s];
				int a;
#ifdef _OPENMP
#pragma omp parallel for schedule(guided) if (nt > 300)
#endif
				for (a = 0; a < nt; a++) {
					const double *v = &C[(size_t)a * ((size_t)a + 1) / 2];
					const int i = map[rt[a]];
					double *p = &P[(size_t)i * w];
					int b = 0;
					for (; b <= a; b++) {
						const int j = map[rt[b]];
						if (j >= w) break;
						p[j] += v[b];
					}
					if (b > a) continue;
					double *u = &U[(size_t)(i - w) * ((size_t)(i - w) + 1) / 2];
					for (; b <= a; b++) u[map[rt[b]] - w] += v[b];
				}
			}
			free(Ur[t]); Ur[t] = NULL;
			free(Ui[t]); Ui[t] = NULL;
		}

		const int e = front_factor(m, w, Pr, Pi, Ur[s], Ui[s], &S->dr[f], (cplx ? &S->di[f] : NULL), Wr, Wi, !cplx);
		if (e > 0) { ierr = f + e; break; }
		for (int k = f; k < f + w; k++) {
			const double d = cplx ? sqrt((S->dr[k] * S->dr[k]) + (S->di[k] * S->di[k])) : S->dr[k];
			if ((a0[k] > 0) && ((d / a0[k]) < pm)) pm = d / a0[k];
		}
	}
	if (Ur != NULL) for (int s = 0; s < ns; s++) free(Ur[s]);
	if (Ui != NULL) for (int s = 0; s < ns; s++) free(Ui[s]);
	free(Ur); free(Ui); free(Wr); free(Wi); free(a0); free(map);
	*pmin = pm;

	return ierr;
}


// 代入。bi / xi は実対称のとき NULL。固定した未知数は恒等行 (x = b)
void sldl_solve(const sldl_t *S, const double *br, const double *bi, double *xr, double *xi)
{
	const int nf = S->nf, cplx = (S->Li != NULL);
	double *yr = (double *)malloc(((size_t)nf + 1) * sizeof(double));
	double *yi = (double *)calloc((size_t)nf + 1, sizeof(double));
	for (int k = 0; k < nf; k++) {
		yr[k] = br[S->perm[k]];
		if (cplx) yi[k] = bi[S->perm[k]];
	}
	for (int pass = 0; pass < 2; pass++) {
		for (int q = 0; q < S->ns; q++) {
			const int s = pass ? (S->ns - 1 - q) : q;		// 前進 (L y = b)、後退 (L^T x = D^-1 y)
			const int f = S->sfirst[s], w = S->sfirst[s + 1] - f;
			const int32_t *ri = &S->ri[S->rp[s]];
			const int m = w + (int)(S->rp[s + 1] - S->rp[s]);
			const double *Lr = &S->Lr[S->lp[s]], *Li = cplx ? &S->Li[S->lp[s]] : NULL;
			for (int a = 0; a < m; a++) {
				const int i = pass ? (m - 1 - a) : a;
				const int g = (i < w) ? f + i : ri[i - w];
				const int k1 = (i < w) ? i : w;
				const double *lr = &Lr[(size_t)i * w], *li = cplx ? &Li[(size_t)i * w] : NULL;
				if (!pass) {
					double sr = yr[g], si = yi[g];
					for (int k = 0; k < k1; k++) {
						sr -= cplx ? ((lr[k] * yr[f + k]) - (li[k] * yi[f + k])) : (lr[k] * yr[f + k]);
						if (cplx) si -= (lr[k] * yi[f + k]) + (li[k] * yr[f + k]);
					}
					yr[g] = sr;
					yi[g] = si;
				}
				else {
					const double vr = yr[g], vi = yi[g];
					for (int k = 0; k < k1; k++) {
						yr[f + k] -= cplx ? ((lr[k] * vr) - (li[k] * vi)) : (lr[k] * vr);
						if (cplx) yi[f + k] -= (lr[k] * vi) + (li[k] * vr);
					}
				}
			}
		}
		if (pass) break;
		for (int k = 0; k < nf; k++) {
			if (!cplx) yr[k] /= S->dr[k];
			else {
				const double er = S->dr[k], ei = S->di[k], e2 = (er * er) + (ei * ei), ur = yr[k], ui = yi[k];
				yr[k] = ((ur * er) + (ui * ei)) / e2;
				yi[k] = ((ui * er) - (ur * ei)) / e2;
			}
		}
	}
	for (int i = 0; i < S->n; i++) {
		const int k = S->ip[i];
		xr[i] = (k >= 0) ? yr[k] : br[i];
		if (cplx) xi[i] = (k >= 0) ? yi[k] : bi[i];
	}
	free(yr); free(yi);
}
