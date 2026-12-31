/*
OpenFEM post processor (ofe_post)

ofe.out を読み、回路パラメータを CSV と SPICE サブサーキットに書き出す。
ソルバー本体のグローバルには依存しない (単体で動く)。

出力:
	rlc.csv       行列 (C, L, G, R) の一覧
	ofe_circuit.sp  等価回路 (.SUBCKT)
*/

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define FN_out   "ofe.out"
#define FN_csv   "rlc.csv"
#define FN_spice "ofe_circuit.sp"
#define OUT_MAGIC "OFEOUT05"

typedef struct {
	int32_t np;
	int32_t haveC, haveL, haveR, nsection, haveM, haveS, haveF, havePfe;
	int32_t nsweep;			// 周波数掃引の点数 (0 : 掃引なし)
	double  fsweep0, fsweep1;
	int32_t tline;
	double  length, volt, freq;
	char    title[256];
	double  *c, *l, *g, *r, *m, *s, *rf, *lf, *pfe;
	const double *lind;			// 等価回路に使う L
	const double *rser;			// 等価回路に使う直列 R
} result_t;


static int readout(const char *fname, result_t *res)
{
	char magic[8];

	FILE *fp = fopen(fname, "rb");
	if (fp == NULL) {
		printf("*** file %s open error.\n", fname);
		return 1;
	}

	int ierr = 0;
	int32_t flag[9];
	double dval[5];
	if ((fread(magic, 1, 8, fp) != 8) || memcmp(magic, OUT_MAGIC, 8)) {
		printf("*** %s is not an %s output file.\n", fname, "OpenFEM");
		ierr = 1;
	}
	if (!ierr) {
		if ((fread(&res->np, sizeof(int32_t), 1, fp) != 1) ||
		    (fread(flag, sizeof(int32_t), 9, fp) != 9) ||
		    (fread(&res->tline, sizeof(int32_t), 1, fp) != 1) ||
		    (fread(dval, sizeof(double), 5, fp) != 5) ||
		    (fread(res->title, 1, sizeof(res->title), fp) != sizeof(res->title))) {
			printf("*** %s is broken.\n", fname);
			ierr = 1;
		}
	}
	if (!ierr) {
		res->haveC   = flag[0];
		res->haveL   = flag[1];
		res->haveR   = flag[2];
		res->nsection = ((flag[3] > 0) ? flag[3] : 1);
		res->haveM   = flag[4];
		res->haveS   = flag[5];
		res->haveF   = flag[6];
		res->havePfe = flag[7];
		res->nsweep  = flag[8];
		res->length  = dval[0];
		res->volt    = dval[1];
		res->freq    = dval[2];
		res->fsweep0 = dval[3];
		res->fsweep1 = dval[4];
		res->title[sizeof(res->title) - 1] = '\0';

		const size_t nn = (size_t)res->np * res->np;
		if ((res->np < 1) || (nn > 1000000)) {
			printf("*** invalid port count in %s.\n", fname);
			ierr = 1;
		}
		else {
			res->c = (double *)malloc(nn * sizeof(double));
			res->l = (double *)malloc(nn * sizeof(double));
			res->g = (double *)malloc(nn * sizeof(double));
			res->r = (double *)malloc(nn * sizeof(double));
			res->m  = (double *)malloc(nn * sizeof(double));
			res->s  = (double *)malloc(nn * sizeof(double));
			res->rf = (double *)malloc(nn * sizeof(double));
			res->lf = (double *)malloc(nn * sizeof(double));
			res->pfe = (double *)malloc(nn * sizeof(double));
			if (!res->c || !res->l || !res->g || !res->r || !res->m || !res->s || !res->rf || !res->lf || !res->pfe) {
				printf("*** out of memory reading %s\n", fname);
				ierr = 1;
			}
			else if ((fread(res->c, sizeof(double), nn, fp) != nn) ||
			    (fread(res->l, sizeof(double), nn, fp) != nn) ||
			    (fread(res->g, sizeof(double), nn, fp) != nn) ||
			    (fread(res->r, sizeof(double), nn, fp) != nn) ||
			    (fread(res->m, sizeof(double), nn, fp) != nn) ||
			    (fread(res->s, sizeof(double), nn, fp) != nn) ||
			    (fread(res->rf, sizeof(double), nn, fp) != nn) ||
			    (fread(res->lf, sizeof(double), nn, fp) != nn) ||
			    (fread(res->pfe, sizeof(double), nn, fp) != nn)) {
				printf("*** %s is broken (matrix).\n", fname);
				ierr = 1;
			}
			// 等価回路に使う L / 直列 R の優先順位:
			//   L : 渦電流 L(f) > TEM (外部) > 静磁場 L_dc
			//   R : 渦電流 R(f) > DC 直列抵抗 Rs
			res->lind = (res->haveF ? res->lf : (res->haveL ? res->l : res->m));
			res->rser = (res->haveF ? res->rf : res->s);
		}
	}

	fclose(fp);

	return ierr;
}


static void write_matrix_csv(FILE *fp, const char *name, const char *unit,
	const double *m, int np)
{
	fprintf(fp, "%s,%s\n", name, unit);
	fprintf(fp, "i\\j");
	for (int j = 0; j < np; j++) {
		fprintf(fp, ",%d", j + 1);
	}
	fprintf(fp, "\n");
	for (int i = 0; i < np; i++) {
		fprintf(fp, "%d", i + 1);
		for (int j = 0; j < np; j++) {
			fprintf(fp, ",%.8e", m[(i * np) + j]);
		}
		fprintf(fp, "\n");
	}
	fprintf(fp, "\n");
}


static void write_csv(const result_t *res)
{
	FILE *fp = fopen(FN_csv, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", FN_csv);
		return;
	}

	const int pul = (res->tline != 0);
	const int np = res->np;

	fprintf(fp, "title,%s\n", res->title);
	fprintf(fp, "ports,%d\n", np);
	fprintf(fp, "per unit length,%s\n", (pul ? "yes" : "no"));
	if (pul) fprintf(fp, "line length (equivalent circuit) [m],%.8e\n", res->length);
	// 周波数掃引したときは、この CSV が**最後の 1 点**であることを明記する。
	// 黙って 1 点だけ出すと「掃引の結果」と誤読される
	if (res->nsweep > 0) {
		fprintf(fp, "frequency sweep points,%d\n", res->nsweep);
		fprintf(fp, "sweep range [Hz],%.8e,%.8e\n", res->fsweep0, res->fsweep1);
		fprintf(fp, "note,the matrices below are the LAST sweep point (f = %.8e Hz); "
			"see ofe_sweep.csv for all points\n", res->freq);
	}
	fprintf(fp, "\n");

	if (res->haveC) {
		write_matrix_csv(fp, "C", (pul ? "F/m" : "F"), res->c, np);
		fprintf(fp, "SPICE capacitance,%s\n", (pul ? "F/m" : "F"));
		for (int i = 0; i < np; i++) {
			double sum = 0;
			for (int j = 0; j < np; j++) sum += res->c[(i * np) + j];
			fprintf(fp, "C(%d;gnd),%.8e\n", i + 1, sum);
		}
		for (int i = 0; i < np; i++) {
			for (int j = i + 1; j < np; j++) {
				fprintf(fp, "C(%d;%d),%.8e\n", i + 1, j + 1, -res->c[(i * np) + j]);
			}
		}
		fprintf(fp, "\n");
	}
	if (res->haveL) write_matrix_csv(fp, "L", "H/m", res->l, np);
	if (res->haveM) write_matrix_csv(fp, "Ldc", "H/m", res->m, np);
	if (res->haveR) {
		if (res->freq > 0) fprintf(fp, "frequency [Hz],%.8e\n\n", res->freq);
		write_matrix_csv(fp, "G", (pul ? "S/m" : "S"), res->g, np);
		write_matrix_csv(fp, "R", (pul ? "ohm*m" : "ohm"), res->r, np);
	}
	if (res->haveS) write_matrix_csv(fp, "Rs", "ohm/m", res->s, np);
	if (res->haveF) {
		write_matrix_csv(fp, "Rf", (pul ? "ohm/m" : "ohm"), res->rf, np);
		write_matrix_csv(fp, "Lf", (pul ? "H/m" : "H"), res->lf, np);
	}
	if (res->havePfe) {
		// 鉄損は重ね合わせが効かないので行列ではなく「駆動ポート毎の値」
		fprintf(fp, "\nPfe,%s\n", (pul ? "W/m" : "W"));
		fprintf(fp, "port,value\n");
		for (int i = 0; i < np; i++) {
			fprintf(fp, "%d,%.8e\n", i + 1, res->pfe[(i * np) + i]);
		}
	}

	// Z0 は高周波量なので L(f) (低周波では内部インダクタンスを含む) は使わない
	// (ofe.log = sol/outputRLC.c と同じ選び方)
	const double *lz = (res->haveL ? res->l : res->m);
	if (res->haveC && (res->haveL || res->haveM) && (np == 1)
	 && (res->c[0] > 0) && (lz[0] > 0)) {
		const double c = 2.99792458e8;
		fprintf(fp, "Z0 [ohm],%.8e\n", sqrt(lz[0] / res->c[0]));
		fprintf(fp, "eps_eff,%.8e\n", c * c * lz[0] * res->c[0]);
		fprintf(fp, "delay [s/m],%.8e\n", sqrt(lz[0] * res->c[0]));
	}

	fclose(fp);
	printf("output : %s\n", FN_csv);
	if (res->nsweep > 0) {
		printf("note   : frequency sweep of %d points; %s holds the LAST point "
			"(f = %.4e Hz). All points are in ofe_sweep.csv\n",
			res->nsweep, FN_csv, res->freq);
	}
}


// 直列 R の非対角 R_ij (帰路の共有・近接効果) を回路に入れるか。
// 対角の表示桁 (%.6e) に届かない大きさは書かない (理想導体の帰路なら 0)
static int mutual_r(const result_t *res, int i, int j)
{
	const int np = res->np;
	if ((i == j) || (!res->haveS && !res->haveF)) return 0;
	const double rii = res->rser[(i * np) + i];
	const double rjj = res->rser[(j * np) + j];
	if (!(rii > 0) || !(rjj > 0)) return 0;		// 枝の無いポートの VS を参照しない
	return fabs(res->rser[(i * np) + j]) > 1e-7 * sqrt(rii * rjj);
}


// ポート i の s 段目の直列枝 (na -> nb) : R、R_ij (j != i)、L の順に並べる。
// V_i = sum_j R_ij I_j の非対角は、各線路の 0 V 電源 VS で電流を測り CCVS (H) で入れる
// (R_ij の符号によらず厳密。R だけの網では負の値や np > 2 を一般に表せない)
static void write_series(FILE *fp, const result_t *res, int i, int s, double len,
	const char *na, const char *nb)
{
	const int np = res->np;
	char n1[64], n2[64];

	snprintf(n1, sizeof(n1), "%s", na);
	if ((res->haveS || res->haveF) && (res->rser[(i * np) + i] > 0)) {
		sprintf(n2, "NR%d_%d", i + 1, s + 1);
		fprintf(fp, "R%d_%d %s %s %.6e\n", i + 1, s + 1, n1, n2,
			res->rser[(i * np) + i] * len);
		strcpy(n1, n2);
	}

	int sense = 0;
	for (int j = 0; j < np; j++) {
		if (mutual_r(res, i, j) || mutual_r(res, j, i)) sense = 1;
	}
	if (sense) {
		sprintf(n2, "NS%d_%d", i + 1, s + 1);
		fprintf(fp, "VS%d_%d %s %s 0\n", i + 1, s + 1, n1, n2);
		strcpy(n1, n2);
	}
	for (int j = 0; j < np; j++) {
		if (mutual_r(res, i, j)) {
			sprintf(n2, "NH%d_%d_%d", i + 1, j + 1, s + 1);
			fprintf(fp, "H%d_%d_%d %s %s VS%d_%d %.6e\n", i + 1, j + 1, s + 1, n1, n2,
				j + 1, s + 1, res->rser[(i * np) + j] * len);
			strcpy(n1, n2);
		}
	}

	if ((res->haveL || res->haveM || res->haveF) && (res->lind[(i * np) + i] > 0)) {
		fprintf(fp, "L%d_%d %s %s %.6e\n", i + 1, s + 1, n1, nb,
			res->lind[(i * np) + i] * len);
	}
	else if (strcmp(n1, nb)) {
		fprintf(fp, "V%d_%d %s %s 0\n", i + 1, s + 1, n1, nb);
	}
}


// s 段目のポート i, j の相互インダクタンス
static void write_mutual_l(FILE *fp, const result_t *res, int i, int j, int s)
{
	const int np = res->np;

	if (!res->haveL && !res->haveM && !res->haveF) return;
	const double lii = res->lind[(i * np) + i];
	const double ljj = res->lind[(j * np) + j];
	const double lij = res->lind[(i * np) + j];
	if ((lii > 0) && (ljj > 0)) {
		const double kc = lij / sqrt(lii * ljj);
		if (fabs(kc) > 1e-12) {
			fprintf(fp, "K%d%d_%d L%d_%d L%d_%d %.6f\n",
				i + 1, j + 1, s + 1, i + 1, s + 1, j + 1, s + 1, kc);
		}
	}
}


// 等価回路 (SPICE サブサーキット)
static void write_spice(const result_t *res)
{
	FILE *fp = fopen(FN_spice, "w");
	if (fp == NULL) {
		printf("*** file %s open error.\n", FN_spice);
		return;
	}

	const int np = res->np;
	const int pul = (res->tline != 0);
	const int ns = (pul ? res->nsection : 1);
	// 単位長あたりの値を段あたりの値に直す係数
	const double len = (pul ? (res->length / ns) : 1.0);

	fprintf(fp, "* %s : equivalent circuit generated by OpenFEM\n", res->title);
	fprintf(fp, "* ports = %d, %s\n", np, (pul ? "distributed (RLGC ladder)" : "lumped"));
	if ((pul && (res->haveL || res->haveM)) || res->haveF) {
		fprintf(fp, "* L = %s\n",
			(res->haveF ? "eddy current L(f) (incl. skin effect)" :
			 res->haveL ? "TEM (external only)" : "magnetostatic (incl. internal)"));
	}
	if (res->haveF) {
		fprintf(fp, "* series R is the eddy current R(f) at %.6e [Hz]\n", res->freq);
	}
	else if (res->haveS) {
		fprintf(fp, "* series R is the DC conductor resistance (no skin effect)\n");
	}
	if (res->freq > 0) fprintf(fp, "* shunt G evaluated at %.6e [Hz]\n", res->freq);
	if (pul) fprintf(fp, "* line length = %.6e [m], sections = %d\n", res->length, ns);
	fprintf(fp, "* REF is the reference conductor (conductor 0); it may be tied to any node\n");
	fprintf(fp, "*\n");

	fprintf(fp, ".SUBCKT OFE_CIRCUIT");
	for (int i = 0; i < np; i++) {
		fprintf(fp, " IN%d", i + 1);
	}
	if (pul) {
		for (int i = 0; i < np; i++) {
			fprintf(fp, " OUT%d", i + 1);
		}
	}
	// 基準端子の名前に GND を使わないこと : ngspice などは gnd を回路全体の節点 0 として扱い、サブサーキットの端子でも
	// 黙って無視する (端子を 0 以外につなぐと電流が全体の接地に流れ、直列のインピーダンスが 1000 倍以上ずれた、実測)
	fprintf(fp, " REF\n");

	if (!pul) {
		// 集中定数 : ポート - REF 間、ポート間の C と R
		for (int i = 0; i < np; i++) {
			double sum = 0;
			for (int j = 0; j < np; j++) sum += res->c[(i * np) + j];
			if (res->haveC && (sum > 0)) {
				fprintf(fp, "C%d_G IN%d REF %.6e\n", i + 1, i + 1, sum);
			}
		}
		for (int i = 0; i < np; i++) {
			for (int j = i + 1; j < np; j++) {
				const double cm = -res->c[(i * np) + j];
				if (res->haveC && (cm > 0)) {
					fprintf(fp, "C%d_%d IN%d IN%d %.6e\n", i + 1, j + 1, i + 1, j + 1, cm);
				}
			}
		}
		// A を併用したときの R (DC) は R(f) + L(f) と同じ電流路。並列に書くと 2 重になる (低周波の抵抗が半分)
		if (res->haveR && res->haveF) {
			fprintf(fp, "* the DC resistance (analysis R) is the same current path as R(f) and is left out\n");
		}
		if (res->haveR && !res->haveF) {
			for (int i = 0; i < np; i++) {
				double sum = 0;
				for (int j = 0; j < np; j++) sum += res->g[(i * np) + j];
				if (sum > 0) {
					fprintf(fp, "R%d_G IN%d REF %.6e\n", i + 1, i + 1, 1 / sum);
				}
			}
			for (int i = 0; i < np; i++) {
				for (int j = i + 1; j < np; j++) {
					const double gm = -res->g[(i * np) + j];
					if (gm > 0) {
						fprintf(fp, "R%d_%d IN%d IN%d %.6e\n", i + 1, j + 1, i + 1, j + 1, 1 / gm);
					}
				}
			}
		}
		if (res->haveF) {
			// 3 次元渦電流 (A) : ポート - REF 間の直列 R(f) + L(f)、V = (R + jωL) I
			for (int i = 0; i < np; i++) {
				const double rii = res->rf[(i * np) + i];
				const double lii = res->lf[(i * np) + i];
				if (!(rii > 0) || !(lii > 0)) {
					printf("*** warning : port %d has R(f) = %.6e, L(f) = %.6e; "
						"the non-positive one is left out of %s\n", i + 1, rii, lii, FN_spice);
					fprintf(fp, "* warning : port %d has R(f) = %.6e, L(f) = %.6e; "
						"the non-positive one is left out\n", i + 1, rii, lii);
				}
				if ((rii > 0) || (lii > 0)) {
					char na[64];
					sprintf(na, "IN%d", i + 1);
					write_series(fp, res, i, 0, 1.0, na, "REF");
				}
			}
			for (int i = 0; i < np; i++) {
				for (int j = i + 1; j < np; j++) {
					write_mutual_l(fp, res, i, j, 0);
				}
			}
		}
		if (!res->haveC && !res->haveR && !res->haveF) {
			printf("*** warning : %s has no C, R or R(f)/L(f); the subcircuit in %s is empty\n",
				FN_out, FN_spice);
		}
	}
	else {
		// 分布定数 : ns 段の RLGC 梯子 (直列 L、並列 C/G)
		for (int s = 0; s < ns; s++) {
			fprintf(fp, "* --- section %d ---\n", s + 1);
			for (int i = 0; i < np; i++) {
				// 節点名 : N<port>_<section>  (0 段目の入口は IN<port>)
				char na[64], nb[64];
				if (s == 0) sprintf(na, "IN%d", i + 1);
				else        sprintf(na, "N%d_%d", i + 1, s);
				if (s == ns - 1) sprintf(nb, "OUT%d", i + 1);
				else             sprintf(nb, "N%d_%d", i + 1, s + 1);

				write_series(fp, res, i, s, len, na, nb);

				double sum = 0;
				for (int j = 0; j < np; j++) sum += res->c[(i * np) + j];
				if (res->haveC && (sum > 0)) {
					fprintf(fp, "C%d_%d %s REF %.6e\n", i + 1, s + 1, nb, sum * len);
				}
				if (res->haveR) {
					double gsum = 0;
					for (int j = 0; j < np; j++) gsum += res->g[(i * np) + j];
					if (gsum > 0) {
						// 並列コンダクタンス G は抵抗 1/G で表す
						fprintf(fp, "RG%d_%d %s REF %.6e\n", i + 1, s + 1, nb, 1 / (gsum * len));
					}
				}
			}
			// 線路間の結合
			for (int i = 0; i < np; i++) {
				for (int j = i + 1; j < np; j++) {
					char nb1[64], nb2[64];
					if (s == ns - 1) { sprintf(nb1, "OUT%d", i + 1); sprintf(nb2, "OUT%d", j + 1); }
					else             { sprintf(nb1, "N%d_%d", i + 1, s + 1); sprintf(nb2, "N%d_%d", j + 1, s + 1); }
					const double cm = -res->c[(i * np) + j];
					if (res->haveC && (cm > 0)) {
						fprintf(fp, "CM%d%d_%d %s %s %.6e\n", i + 1, j + 1, s + 1, nb1, nb2, cm * len);
					}
					const double gm = -res->g[(i * np) + j];
					if (res->haveR && (gm > 0)) {
						fprintf(fp, "RGM%d%d_%d %s %s %.6e\n", i + 1, j + 1, s + 1, nb1, nb2, 1 / (gm * len));
					}
					write_mutual_l(fp, res, i, j, s);
				}
			}
		}
	}

	fprintf(fp, ".ENDS OFE_CIRCUIT\n");

	fclose(fp);
	printf("output : %s\n", FN_spice);
}


int main(int argc, char *argv[])
{
	result_t res;
	memset(&res, 0, sizeof(res));

	const char *fname = FN_out;
	for (int n = 1; n < argc; n++) {
		if (!strcmp(argv[n], "-n")) {
			n++;			// スレッド指定は互換のため受け付けて無視する
		}
		else if (strstr(argv[n], ".out") != NULL) {
			fname = argv[n];
		}
	}

	if (readout(fname, &res)) return 1;

	write_csv(&res);
	write_spice(&res);

	free(res.c);
	free(res.l);
	free(res.g);
	free(res.r);
	free(res.m);
	free(res.s);
	free(res.rf);
	free(res.lf);
	free(res.pfe);

	return 0;
}
