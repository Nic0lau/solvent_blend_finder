#include <math.h>
#include <stdlib.h>

#include "hsp.h"

struct hsp_point *
hsp_point_create(char *name, float dD, float dP, float dH)
{
	struct hsp_point *p;
	size_t i;

	if (!(p = calloc(1, sizeof(struct hsp_point))))
		return NULL;

	p->dD = dD;
	p->dP = dP;
	p->dH = dH;
	if (name)
		for (i = 0; i < MAX_NAME_SIZE - 1 && name[i]; i++)
			p->name[i] = name[i];

	return p;
}

struct hsp_solvent_list *
hsp_solvent_list_create(struct hsp_point **solvents, size_t len)
{
	struct hsp_solvent_list *sl;

	if (!(sl = malloc(sizeof(struct hsp_solvent_list))))
		return NULL;

	sl->solvents = solvents;
	sl->len = len;

	return sl;
}

struct hsp_sphere *
hsp_sphere_create(struct hsp_point *center, float radius)
{
	struct hsp_sphere *s;

	if (!(s = malloc(sizeof(struct hsp_sphere))))
		return NULL;

	s->center = center;
	s->radius = radius;

	return s;
}

struct hsp_polymer_list *
hsp_polymer_list_create(struct hsp_sphere **polymers, size_t len)
{
	struct hsp_polymer_list *pl;

	if (!(pl = malloc(sizeof(struct hsp_polymer_list))))
		return NULL;

	pl->polymers = polymers;
	pl->len = len;

	return pl;
}

struct hsp_blend *
hsp_blend_create(struct hsp_solvent_list *sl, float *concentrations)
{
	struct hsp_blend *b;
	float dD, dP, dH;
	size_t i;

	if (!(b = malloc(sizeof(struct hsp_blend))))
		return NULL;

	b->composition = sl;
	b->concentrations = concentrations;

	for (i = 0, dD = 0, dP = 0, dH = 0; i < sl->len; i++) {
		dD += sl->solvents[i]->dD * concentrations[i] / 100;
		dP += sl->solvents[i]->dP * concentrations[i] / 100;
		dH += sl->solvents[i]->dH * concentrations[i] / 100;
	}

	b->point = hsp_point_create(NULL, dD, dP, dH);

	return b;
}

double
calculate_RED(struct hsp_blend *b, struct hsp_sphere *poly)
{
	return sqrt((4 * pow((b->point->dD - poly->center->dD), 2)) +
			pow((b->point->dP - poly->center->dP), 2) +
			pow((b->point->dH - poly->center->dH), 2)) / poly->radius;
}

struct hsp_blend_score *
hsp_blend_score_create(struct hsp_blend *b, double score)
{
	struct hsp_blend_score *bs;

	if (!(bs = malloc(sizeof(struct hsp_blend_score))))
		return NULL;

	bs->blend = b;
	bs->score = score;
	bs->left = NULL;
	bs->right = NULL;

	return bs;
}

struct hsp_blend_score *
hsp_blend_score_insert(struct hsp_blend_score *root, struct hsp_blend_score *node)
{
	if (root == NULL)
		return node;

	if (node->score < root->score)
		root->left = hsp_blend_score_insert(root->left, node);
	else
		root->right = hsp_blend_score_insert(root->right, node);	
	
	return root;
}
