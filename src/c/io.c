#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hsp.h"
#include "io.h"

static int _count_file_lines(FILE *fp);
static void _write_each_blend_score(char *s, size_t buf_len, struct hsp_blend_score *root, size_t max_solvent_len, FILE *fp);
static char *_create_result_header(char *header, size_t desc_len, struct hsp_blend_score *bs, size_t max_solvent_len);
static char *_hsp_blend_score_describe(char *desc, size_t desc_len, struct hsp_blend_score *bs, size_t max_solvent_len);

static int
_count_file_lines(FILE *fp)
{
	char buf[BUFSIZ] = {'\0'};
	size_t i, br, line_amount;

	for (line_amount = 0; (br = fread(buf, 1, BUFSIZ, fp)) > 0;) {
		if (ferror(fp))
			return -1;
		for (i = 0; i < br; i++)
			if (buf[i] == '\n')
				line_amount++;
		if (feof(fp))
			break;
	}

	clearerr(fp);
	if (fseek(fp, 0L, SEEK_SET) < 0)
		return -1;

	return line_amount;
}

static void
_write_each_blend_score(char *s, size_t desc_len, struct hsp_blend_score *root, size_t max_solvent_len, FILE *fp)
{
	char *t;

	if (root) {
		_write_each_blend_score(s, desc_len, root->left, max_solvent_len, fp);
		if (!(t = _hsp_blend_score_describe(s, desc_len, root, max_solvent_len)))
			return;
		if (!fputs(t, fp))
			return;
		_write_each_blend_score(s, desc_len, root->right, max_solvent_len, fp);
	}
}

struct hsp_polymer_list *
read_polymers(char *file)
{
	char buf[MAX_NAME_SIZE * 2] = {'\0'};
	struct hsp_polymer_list *pl;
	struct hsp_sphere **polymers;
	FILE *fp;
	char *tokens[5], *endptr;
	float infos[4];
	size_t i, j;
	int n;

	if (!(fp = fopen(file, "r")))
		return NULL;

	if ((n = _count_file_lines(fp)) < 2) {
		fclose(fp);
		return NULL;
	}

	if (!fgets(buf, MAX_NAME_SIZE * 2, fp)) { /* Ignore CSV header */
		fclose(fp);
		return NULL;
	}

	if (!(polymers = calloc(n - 1, sizeof(struct hsp_sphere *)))) {
		fclose(fp);
		return NULL;
	}

	for (i = 0; fgets(buf, MAX_NAME_SIZE * 2, fp); i++) {
		for (tokens[0] = strtok(buf, CSV_SEPARATOR), j = 1; j < 5; j++)
			tokens[j] = strtok(NULL, CSV_SEPARATOR);

		for (j = 0; j < 4; j++) {
			infos[j] = strtof(tokens[j + 1], &endptr);
			if (endptr == tokens[j + 1]) {
				fprintf(stderr, "[ERROR] Error converting number at line %ld of file %s\n", i + 2, file);
				fclose(fp);
				for (i = 0; (int)i < n - 1; i++) {
					free(polymers[i]->center);
					free(polymers[i]);
				}
				free(polymers);
				return NULL;
			}
		}				

		if (!(polymers[i] = hsp_sphere_create(hsp_point_create(tokens[0], infos[0], infos[1], infos[2]), infos[3])))
			return NULL;

		memset(buf, '\0', MAX_NAME_SIZE * 2);
	}

	fclose(fp);

	if (!(pl = hsp_polymer_list_create(polymers, n - 1))) {
		for (i = 0; (int)i < n - 1; i++) {
			free(polymers[i]->center);
			free(polymers[i]);
		}
		free(polymers);
	}

	return pl;
}

struct hsp_solvent_list *
read_solvents(char *file)
{
	char buf[MAX_NAME_SIZE * 2] = {'\0'};
	struct hsp_solvent_list *sl;
	struct hsp_point **solvents;
	FILE *fp;
	char *tokens[4], *endptr;
	float infos[3];
	size_t i, j;
	int n;

	if (!(fp = fopen(file, "r")))
		return NULL;

	if ((n = _count_file_lines(fp)) < 2) {
		fclose(fp);
		return NULL;
	}

	if (!fgets(buf, MAX_NAME_SIZE * 2, fp)) { /* Ignore CSV header */
		fclose(fp);
		return NULL;
	}

	if (!(solvents = calloc(n - 1, sizeof(struct hsp_point *)))) {
		fclose(fp);
		return NULL;
	}

	for (i = 0; fgets(buf, MAX_NAME_SIZE * 2, fp); i++) {
		for (tokens[0] = strtok(buf, CSV_SEPARATOR), j = 1; j < 4; j++)
			tokens[j] = strtok(NULL, CSV_SEPARATOR);

		for (j = 0; j < 3; j++) {
			infos[j] = strtof(tokens[j + 1], &endptr);
			if (endptr == tokens[j + 1]) {
				fprintf(stderr, "[ERROR] Error converting number at line %ld of file %s\n", i + 2, file);
				fclose(fp);
				for (i = 0; (int)i < n - 1; i++) 
					free(solvents[i]);
				free(solvents);
				return NULL;
			}
		}				

		solvents[i] = hsp_point_create(tokens[0], infos[0], infos[1], infos[2]);

		memset(buf, '\0', MAX_NAME_SIZE * 2);
	}

	if (!(sl = hsp_solvent_list_create(solvents, n - 1))) {
		for (i = 0; (int)i < n - 1; i++) 
			free(solvents[i]);
		free(solvents);
	}

	fclose(fp);
	return sl;
}

static char *
_create_result_header(char *header, size_t buf_len, struct hsp_blend_score *bs, size_t max_solvent_len)
{
	char buf[16] = {'\0'};
	size_t i, j;

	if (!header || buf_len == 0 || !bs)
		return NULL;

	for (i = 0, j = 0, header[0] = '\0'; i < max_solvent_len; i++) {
		snprintf(buf, 16, "Solvent %ld"CSV_SEPARATOR"%%"CSV_SEPARATOR, i + 1);
		j += strnlen(buf, 16);
		if (j < buf_len)
			strncat(header, buf, 16);
		else
			return NULL;
		memset(buf, '\0', 16);
	}
	
	j += sizeof("dD;dP;dH\n");
	if (j < buf_len)
		strcat(header, "dD;dP;dH\n");
	else
		return NULL;

	header[j] = '\0';

	return header;
}

static char *
_hsp_blend_score_describe(char *desc, size_t desc_len, struct hsp_blend_score *bs, size_t max_solvent_len)
{
	char buf[MAX_NAME_SIZE + 16] = {'\0'};
	size_t i, j;

	for (i = 0, j = 0, desc[0] = '\0'; i < max_solvent_len; i++) {
		if (i < bs->blend->composition->len)
			snprintf(buf, MAX_NAME_SIZE + 16, "%s"CSV_SEPARATOR"%f"CSV_SEPARATOR, bs->blend->composition->solvents[i]->name, bs->blend->concentrations[i]);
		else
			snprintf(buf, 3, CSV_SEPARATOR""CSV_SEPARATOR);

		j += strnlen(buf, MAX_NAME_SIZE + 16);
		if (j < desc_len)
			strncat(desc, buf, MAX_NAME_SIZE + 16);
		else
			return NULL;
		memset(buf, '\0', MAX_NAME_SIZE + 16);
	}

	snprintf(buf, MAX_NAME_SIZE + 16,  "%f"CSV_SEPARATOR"%f"CSV_SEPARATOR"%f\n", bs->blend->point->dD, bs->blend->point->dP, bs->blend->point->dH);
	j += strnlen(buf, MAX_NAME_SIZE + 16);
	if (j < desc_len)
		strncat(desc, buf, MAX_NAME_SIZE + 16);
	else
		return NULL;

	desc[j] = '\0';

	return desc;
}

int
write_results(struct hsp_blend_score *root, size_t max_solvent_len, char *file)
{
	FILE *fp;
	char *s;

	if (!(fp = fopen(file, "w")))
		return -1;

	if (!(s = calloc(1, max_solvent_len * (MAX_NAME_SIZE + 16)))) {
		fclose(fp);
		return -1;
	}

	s = _create_result_header(s, max_solvent_len * (MAX_NAME_SIZE + 16), root, max_solvent_len);

	if (!fputs(s, fp)) {
		fclose(fp);
		free(s);
		return -1;
	}
	
	_write_each_blend_score(s, max_solvent_len * (MAX_NAME_SIZE + 16), root, max_solvent_len, fp);

	free(s);
	fclose(fp);

	return 0;
}
