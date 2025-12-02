#include <stdio.h>
#include <stdlib.h>

#include "generators.h"
#include "hsp.h"

typedef struct {
	size_t	n;
	size_t	k;
	size_t	*indices;
	int	first_run;
	int	finished;
} CompCtx;

typedef struct {
	size_t	n;           
	size_t	sum;           
	size_t	*values;
	int	first_run;     
	int	finished;      
} ConcCtx;

static CompCtx *_comp_ctx_create(size_t n, size_t k);
static ConcCtx *_conc_ctx_create(size_t n, size_t sum);
static int _next_comp(CompCtx *ctx);
static int _next_conc(ConcCtx *ctx);

static CompCtx *
_comp_ctx_create(size_t n, size_t k)
{
	CompCtx *ctx;
	size_t i;

	if (!(ctx = malloc(sizeof(CompCtx))))
		return NULL;

	ctx->n = n;
	ctx->k = k;
	ctx->first_run = 1;
	ctx->finished = (k > n) || (k == 0);
    
	if (!ctx->finished) {
		if (!(ctx->indices = malloc(k * sizeof(size_t)))) {
			free(ctx);
			return NULL;
		}
		for (i = 0; i < k; i++)
			ctx->indices[i] = i;
	} else {
		ctx->indices = NULL;
	}
    
	return ctx;
}

static int
_next_comp(CompCtx *ctx)
{
	size_t j;
	int i;

	if (ctx->finished)
		return 0;

	if (ctx->first_run) {
		ctx->first_run = 0;
		return 1;
	}

	for (i = (int)ctx->k - 1; i >= 0 && ctx->indices[i] == ctx->n - ctx->k + i; i--);

	if (i < 0) {
		ctx->finished = 1;
		return 0;
	}

	ctx->indices[i]++;

	for (j = i + 1; j < ctx->k; j++)
		ctx->indices[j] = ctx->indices[j - 1] + 1;

	return 1;
}

static ConcCtx *
_conc_ctx_create(size_t n, size_t sum)
{
	ConcCtx *ctx;
	size_t i;

	if (!(ctx = malloc(sizeof(ConcCtx))))
		return NULL;
	
	ctx->n = n;
	ctx->sum = sum;
	ctx->first_run = 1;
    	ctx->finished = (sum < n) || (n == 0);

	if (!ctx->finished) {
		if (!(ctx->values = malloc(n * sizeof(size_t)))) {
			free(ctx);
			return NULL;
		}

		for (i = 0; i < n - 1; i++)
			ctx->values[i] = 1;
		ctx->values[n - 1] = sum - (n - 1);
	} else {
		ctx->values = NULL;
	}

	return ctx;
}

static int
_next_conc(ConcCtx *ctx)
{
	size_t j, rest, suffix_count, suffix_sum;
	int i;

	if (ctx->finished)
		return 0;
	if (ctx->first_run) {
		ctx->first_run = 0;
		return 1;
	}

	suffix_sum = ctx->values[ctx->n - 1];

	for (i = (int)ctx->n - 2; i >= 0; i--) {
		suffix_count = ctx->n - 1 - i;

		if (suffix_sum > suffix_count)
			break; 

		suffix_sum += ctx->values[i];
	}

	if (i < 0) {
		ctx->finished = 1;
		return 0;
	}

	ctx->values[i]++;

	rest = suffix_sum - 1;

	for (j = i + 1; j < ctx->n - 1; j++) {
		ctx->values[j] = 1;
		rest--;
	}

	ctx->values[ctx->n - 1] = rest;

	return 1;
}

struct hsp_solvent_list *
get_composition(struct hsp_solvent_list *s, size_t n)
{
	struct hsp_solvent_list *comp;
	struct hsp_point **solvents;
	static CompCtx *ctx;
	size_t i;

	if (!ctx && !(ctx = _comp_ctx_create(s->len, n)))
		return NULL;

	if (!_next_comp(ctx)) {
		free(ctx->indices);
		free(ctx);
		ctx = NULL;
		return NULL;
	}

	if (!(solvents = calloc(n, sizeof(struct hsp_point *))))
		return NULL;

        for (i = 0; i < n; i++)
		solvents[i] = s->solvents[ctx->indices[i]];

	if (!(comp = hsp_solvent_list_create(solvents, n))) {
		free(solvents);
		return NULL;
	}

	return comp;
}

float *
get_concentrations(size_t s_len, float step)
{
	float *conc;
	static ConcCtx *ctx;
	size_t i;

	if (!ctx && !(ctx = _conc_ctx_create(s_len, 100/step)))
		return NULL;

	if (!_next_conc(ctx)) {
		free(ctx->values);
		free(ctx);
		ctx = NULL;
		return NULL;
	}

	if (!(conc = malloc(s_len * sizeof(float))))
		return NULL;

        for (i = 0; i < s_len; i++)
		conc[i] = ctx->values[i] * step;

	return conc;
}
