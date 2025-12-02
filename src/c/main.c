#include <getopt.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "generators.h"
#include "hsp.h"
#include "io.h"

#define DEFAULT_POLYMERS_FILE "../../ex/polymers.csv"
#define DEFAULT_SOLVENTS_FILE "../../ex/solvents.csv"
#define DEFAULT_OUTPUT_FILE "results.csv"
#define DEFAULT_STEP_SIZE 1
#define DEFAULT_STEP_SIZE_TEXT "1"

static int full_mode;

static void
print_help(char *prog_name)
{
	printf("Usage: %s [options]\n", prog_name);
	puts("-h, --help\t\tPrints this text");
	puts("-f, --full\t\tEnables full mode");
	puts("-p, --polymers <file>\tCSV file with polymers info");
	puts("-s, --solvents <file>\tCSV file with solvents info");
	puts("-n, --number <int>\tMaximum amount of solvents");
	puts("-o, --output <file>\tOutput file");
	puts("--step <float>\t\tStep size");
	putchar('\n');
	puts("The default polymers info file is "DEFAULT_POLYMERS_FILE);
	puts("The default solvents info file is "DEFAULT_SOLVENTS_FILE);
	puts("The default output file is "DEFAULT_OUTPUT_FILE);
	puts("The default maximum amount of solvents is the biggest possible");
	puts("The default step size is "DEFAULT_STEP_SIZE_TEXT);
	puts("In full mode, the output file will contain all approved blends");
}

int
main(int argc, char **argv)
{
	struct option options[] = {
		{"help",     no_argument,       NULL, 'h'},
		{"full",     no_argument,       NULL, 'f'},
		{"polymers", required_argument, NULL, 'p'},
		{"solvents", required_argument, NULL, 's'},
        	{"number",   required_argument, NULL, 'n'},
        	{"output",   required_argument, NULL, 'o'},
        	{"step",     required_argument, NULL, 6},
        	{NULL,       0,                 NULL, 0}
	};
	struct hsp_polymer_list *pl;
	struct hsp_solvent_list *sl, *comp;
	struct hsp_blend_score *root, *bs;
	struct hsp_blend *b;
	char *endptr, *polymers_file, *solvents_file, *output_file;
	double score, sum;
	float step, *conc;
	size_t i, j;
	long n;
	int opt;

	polymers_file = DEFAULT_POLYMERS_FILE;
	solvents_file = DEFAULT_SOLVENTS_FILE;
	output_file = DEFAULT_OUTPUT_FILE;
	n = 0;
	step = DEFAULT_STEP_SIZE;

	while ((opt = getopt_long(argc, argv, "hfp:s:n:o:", options, NULL)) != -1) {
		switch (opt) {
		case 'h':
			print_help(argv[0]);
			return EXIT_SUCCESS;

		case 'f':
			puts("Full mode on...");
	                full_mode = 1;
        	        break;
		case 'p':
			if (!(polymers_file = strdup(optarg))) {
				perror("strdup");
				return EXIT_FAILURE;
			}
			break;
		case 's':
                	if (!(solvents_file = strdup(optarg))) {
                		perror("strdup");
                		return EXIT_FAILURE;
                	}
                	break;
		case 'n':
			n = strtol(optarg, &endptr, 0);
			if (*endptr != '\0' || n <= 0 ) {
				fputs("[ERROR] --number must be a positive integer\n", stderr);
				return EXIT_FAILURE;
			}
			break;
		case 'o':
			if (!(output_file = strdup(optarg))) {
				perror("strdup");
				return EXIT_FAILURE;
			}
			break;
		case 6:
                	step = strtof(optarg, &endptr);
                	if (*endptr != '\0' || step <= 0) {
                        	fputs("[ERROR] --step must be a positive float number and must divide 100\n", stderr);
                		return EXIT_FAILURE;
                    	}
        		break;
        	case '?':
                	return EXIT_FAILURE;
            	default:
			print_help(argv[0]);
                	return EXIT_FAILURE;
		}
    	}

	if (!(pl = read_polymers(polymers_file))) {
		fprintf(stderr, "[ERROR] Failed to read %s\n", polymers_file);
		return EXIT_FAILURE;
	}
	if (!(sl = read_solvents(solvents_file))) {
		fprintf(stderr, "[ERROR] Failed to read %s\n", solvents_file);
		return EXIT_FAILURE;
	}

	if (n == 0)
		n = sl->len;

	for (root = NULL, i = 1; (long)i <= n; i++) {
		while ((comp = get_composition(sl, i))) {
			while ((conc = get_concentrations(i, step))) {
				if (!(b = hsp_blend_create(comp, conc))) {
					free(conc);
					continue;
				}
				for (sum = 0, j = 0; j < pl->len; j++)
					if ((score = calculate_RED(b, pl->polymers[j])) > 1)
						break;
					else
						sum += score;
				if (j != pl->len) {
					free(conc);
					free(b->point);
					free(b);
					continue;
				}
				if (!full_mode) {
					if (root && sum >= root->score) {
						free(conc);
						free(b->point);
						free(b);
						continue;
					}
				}
				if (!(bs = hsp_blend_score_create(b, sum))) {
					free(conc);
					free(b->point);
					free(b);
					continue;
				}
				if (full_mode) {
					root = hsp_blend_score_insert(root, bs);
				} else {
					if (root) {
						free(root->blend->concentrations);
						free(root->blend->point);
						free(root->blend);
						free(root);
					}
					root = bs;
				}
			}
			if (!full_mode && root && root->blend->composition != comp)
				free(comp);
		}
	}

	if (root) {
		if (write_results(root, n, output_file) < 0) {
			fprintf(stderr, "[ERROR] Failed to write results to %s\n", output_file);
			return EXIT_FAILURE;
		}
	} else {
		puts("No result found!");
	}

	return EXIT_SUCCESS;
}
