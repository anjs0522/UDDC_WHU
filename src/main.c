/**
 * @file main.c
 * @brief Command-line entry point for the standalone UDUC float PPP prototype.
 */
#include "uduc.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void print_usage(const char *argv0) {
    fprintf(stderr,
            "Usage: %s <config-file> [--print-config] [--quiet]\n"
            "\n"
            "The configuration file is a small key = value file.  Relative paths\n"
            "inside it are resolved relative to the configuration file directory.\n",
            argv0);
}

static int make_parent_dir(const char *path) {
    char buffer[1024];
    snprintf(buffer, sizeof(buffer), "%s", path);
    for (char *p = buffer; *p; ++p) {
        if (*p == '\\')
            *p = '/';
    }
    char *slash = strrchr(buffer, '/');
    if (!slash)
        return 0;
    *slash = '\0';
    if (!buffer[0])
        return 0;
    /* Create the directory in one step; the prototype output directory is
     * normally a single level (for example "result"). */
    char command[1200];
#ifdef _WIN32
    snprintf(command, sizeof(command), "mkdir \"%s\" >NUL 2>NUL", buffer);
#else
    snprintf(command, sizeof(command), "mkdir -p \"%s\" 2>/dev/null", buffer);
#endif
    int rc = system(command);
    (void)rc;
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2 || strcmp(argv[1], "-h") == 0 || strcmp(argv[1], "--help") == 0) {
        print_usage(argc > 0 ? argv[0] : "uduc");
        return argc < 2 ? 2 : 0;
    }
    const char *config_path = argv[1];
    int print_config = 0;
    int quiet = 0;
    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--print-config") == 0)
            print_config = 1;
        else if (strcmp(argv[i], "--quiet") == 0)
            quiet = 1;
        else {
            fprintf(stderr, "Unknown option: %s\n", argv[i]);
            print_usage(argv[0]);
            return 2;
        }
    }

    uduc_config_t cfg;
    if (uduc_config_load(&cfg, config_path) != 0)
        return 1;
    if (quiet)
        cfg.verbose = 0;
    if (print_config || cfg.verbose)
        uduc_config_print(&cfg, stdout);

    make_parent_dir(cfg.out_path);
    FILE *output = fopen(cfg.out_path, "w");
    if (!output) {
        fprintf(stderr, "Cannot open output file '%s': %s\n", cfg.out_path, strerror(errno));
        return 1;
    }

    uduc_summary_t summary;
    int rc = uduc_solve(&cfg, output, &summary);
    if (fclose(output) != 0) {
        fprintf(stderr, "Error closing output file '%s'\n", cfg.out_path);
        rc = -1;
    }
    if (rc != 0) {
        fprintf(stderr, "Processing failed\n");
        return 1;
    }
    if (cfg.verbose) {
        printf("Wrote %d epochs to %s\n", summary.n_epochs, cfg.out_path);
    }
    return 0;
}
