#ifndef HSP_H
#define HSP_H

#define MAX_NAME_SIZE 128 

struct hsp_point {
	char	name[MAX_NAME_SIZE];
	float	dD;
	float	dP;
	float	dH;
};
struct hsp_solvent_list {
	struct hsp_point	**solvents;
	size_t			len;
};
struct hsp_sphere {
	struct hsp_point	*center;
	float			radius;
};
struct hsp_polymer_list {
	struct hsp_sphere	**polymers;
	size_t			len;
};
struct hsp_blend {
	struct hsp_point	*point;
	struct hsp_solvent_list	*composition;
	float			*concentrations;
};
struct hsp_blend_score {
	struct hsp_blend	*blend;
	struct hsp_blend_score	*left;
	struct hsp_blend_score	*right;
	double			score;
};

struct hsp_point *hsp_point_create(char *name, float dD, float dP, float dH);
struct hsp_solvent_list *hsp_solvent_list_create(struct hsp_point **solvents, size_t len);
struct hsp_sphere *hsp_sphere_create(struct hsp_point *center, float radius);
struct hsp_polymer_list *hsp_polymer_list_create(struct hsp_sphere **polymers, size_t len);
struct hsp_blend *hsp_blend_create(struct hsp_solvent_list *s, float *concentrations);
double calculate_RED(struct hsp_blend *b, struct hsp_sphere *poly);
struct hsp_blend_score *hsp_blend_score_create(struct hsp_blend *b, double score);
struct hsp_blend_score *hsp_blend_score_insert(struct hsp_blend_score *root, struct hsp_blend_score *node);

#endif
