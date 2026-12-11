#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <string.h>
#include <errno.h>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <filesystem>
#include <system_error>

#include "read_tree.h"
#include "Halo.H"
#include "IO.H"

/* ------------------------------------------------------------
   Main
   ------------------------------------------------------------ */

int main(int argc, char **argv)
{
    int64_t halo_id = 0;
    char *tree_file = NULL;
    char *out_dir = NULL;
    bool have_halo_id = false;
    bool args_ok = true;

    const char *tree_opt = "--tree-file=";
    const char *halo_opt = "--desc-halo-id=";
    const char *out_opt = "--out-dir=";

    for (int i = 1; i < argc; i++)
    {
        if (strncmp(argv[i], tree_opt, strlen(tree_opt)) == 0)
        {
            tree_file = argv[i] + strlen(tree_opt);
        }
        else if (strncmp(argv[i], out_opt, strlen(out_opt)) == 0)
        {
            out_dir = argv[i] + strlen(out_opt);
        }
        else if (strncmp(argv[i], halo_opt, strlen(halo_opt)) == 0)
        {
            const char *val = argv[i] + strlen(halo_opt);
            char *end = NULL;

            errno = 0;
            halo_id = strtoll(val, &end, 10);

            if (*val == '\0' || *end != '\0' || errno != 0)
            {
                fprintf(
                    stderr,
                    "Error: invalid value for --desc-halo-id: '%s'\n",
                    val
                );

                args_ok = false;
            }
            else
            {
                have_halo_id = true;
            }
        }
        else
        {
            fprintf(
                stderr,
                "Error: unrecognized argument '%s'\n",
                argv[i]
            );

            args_ok = false;
        }
    }

    if (!args_ok || !tree_file || *tree_file == '\0' || !have_halo_id ||
        !out_dir || *out_dir == '\0')
    {
        fprintf(
            stderr,
            "Usage: %s --tree-file=<tree.dat> --desc-halo-id=<id> --out-dir=<dir>\n",
            argv[0]
        );

        return 1;
    }

    /* Create the output directory if it does not exist */
    {
        std::error_code ec;
        std::filesystem::create_directories(out_dir, ec);

        if (ec || !std::filesystem::is_directory(out_dir))
        {
            fprintf(
                stderr,
                "Error: cannot create output directory %s\n",
                out_dir
            );

            return 1;
        }
    }

    /*
     * --------------------------------------------------------
     * Read Consistent Trees file
     * --------------------------------------------------------
     */

    read_tree(tree_file);

    printf(
        "Total halos: %" PRId64 "\n",
        all_halos.num_halos
    );

    printf(
        "Number of scale lists: %" PRId64 "\n",
        halo_tree.num_lists
    );

    /*
     * --------------------------------------------------------
     * Find requested halo
     * --------------------------------------------------------
     */

    struct halo *h =
        find_halo(halo_id);

    if (!h)
    {
        fprintf(
            stderr,
            "Error: desc halo id %" PRId64
            " does not exist in tree file %s\n",
            halo_id,
            tree_file
        );

        delete_tree();

        return 1;
    }

    printf(
        "\nStarting halo:\n"
        "ID = %" PRId64 "\n"
        "z  = %.5f\n"
        "x  = %.8f\n"
        "y  = %.8f\n"
        "z  = %.8f\n"
        "num_prog = %" PRId64 "\n\n",
        h->id,
        1.0 / h->scale - 1.0,
        h->pos[0],
        h->pos[1],
        h->pos[2],
        h->num_prog
    );

    std::vector<merger_event> mergers =
    compute_merger_rate(h);

    //print_merger_events(mergers);

    compute_population_merger_rate();    

    /*
     * --------------------------------------------------------
     * Build cumulative merger-tree VTK files.
     * --------------------------------------------------------
     */

    //build_merger_tree_vtk(h);


    compute_mean_merger_rate(out_dir);

    delete_tree();

    return 0;
}

