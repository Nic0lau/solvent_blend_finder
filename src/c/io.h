#ifndef IO_H
#define IO_H

#define CSV_SEPARATOR ";"

struct hsp_polymer_list *read_polymers(char *file);
struct hsp_solvent_list *read_solvents(char *file);
int write_results(struct hsp_blend_score *root, size_t biggest_len, char *file);

#endif
