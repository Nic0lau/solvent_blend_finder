#ifndef GENERATORS_H 
#define GENERATORS_H

struct hsp_solvent_list *get_composition(struct hsp_solvent_list *s, size_t n);
float *get_concentrations(size_t s_len, float step);

#endif
