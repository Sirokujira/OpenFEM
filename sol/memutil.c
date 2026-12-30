/*
memutil.c

メモリの確保。fem.h のマクロで malloc / calloc / realloc はすべてここを通り、足りなければ必要量を書いて
終了コード 1 で止める (戻り値を確かめていない箇所が数百あり、NULL への書き込みで異常終了していた)。
失敗しても続ける・自分で片付ける箇所だけが try_malloc / try_calloc / try_realloc を呼ぶ (失敗は NULL)。
*/

#include "fem.h"
#include "fem_prototype.h"

// ここだけは標準の関数を直接呼ぶ
#undef malloc
#undef calloc
#undef realloc

static FILE *MemLog = NULL;


// 失敗を書き残すログ (main が開いたあとに渡す)
void mem_set_log(FILE *fp)
{
	MemLog = fp;
}


static void mem_fail(double byte)
{
	char msg[160];
	snprintf(msg, sizeof(msg), "*** out of memory : cannot allocate %.3g MB; "
		"use a coarser mesh or a lower element order", byte / (1024.0 * 1024.0));
	printf("%s\n", msg);
	fflush(stdout);
	if (MemLog != NULL) {
		fprintf(MemLog, "%s\n", msg);
		fflush(MemLog);
	}
	// 1 つの rank だけが止まると、他の rank が通信を待ち続ける
	mpi_abort(1);
	exit(1);
}


// 大きさ 0 は 1 バイトにする (NULL を返す処理系があり、失敗と区別できない)
void *try_malloc(size_t n)
{
	return malloc((n > 0) ? n : 1);
}


void *try_calloc(size_t n, size_t size)
{
	return (((n > 0) && (size > 0)) ? calloc(n, size) : calloc(1, 1));
}


void *try_realloc(void *p, size_t n)
{
	return realloc(p, (n > 0) ? n : 1);
}


void *mem_malloc(size_t n)
{
	void *p = try_malloc(n);
	if (p == NULL) mem_fail((double)n);
	return p;
}


void *mem_calloc(size_t n, size_t size)
{
	void *p = try_calloc(n, size);
	if (p == NULL) mem_fail((double)n * (double)size);
	return p;
}


void *mem_realloc(void *p, size_t n)
{
	void *q = try_realloc(p, n);
	if (q == NULL) mem_fail((double)n);
	return q;
}
