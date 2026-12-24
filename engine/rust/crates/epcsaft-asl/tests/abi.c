#define NO_STDIO1
#define No_AE_redefs
#include "funcadd.h"
#include <assert.h>
#include <dlfcn.h>
#include <stddef.h>
#include <stdio.h>
#include <math.h>
#include <string.h>

static int registrations;
static AmplExports host;
static rfunc callbacks[45];
static const char *const names[] = {
    "epcsaft_equilibrium_phase_component_amount",
    "epcsaft_equilibrium_system_enthalpy",
    "epcsaft_equilibrium_solid_amount",
    "epcsaft_equilibrium_phase_enthalpy",
    "epcsaft_equilibrium_solid_enthalpy",
    "epcsaft_equilibrium_solid_saturation_index",
    "epcsaft_equilibrium_phase_component_amount_first_order",
    "epcsaft_equilibrium_system_enthalpy_first_order",
    "epcsaft_equilibrium_solid_amount_first_order",
    "epcsaft_equilibrium_phase_enthalpy_first_order",
    "epcsaft_equilibrium_solid_enthalpy_first_order",
    "epcsaft_equilibrium_solid_saturation_index_first_order",
    "epcsaft_equilibrium_phase_component_amount_value",
    "epcsaft_equilibrium_system_enthalpy_value",
    "epcsaft_equilibrium_solid_amount_value",
    "epcsaft_equilibrium_phase_enthalpy_value",
    "epcsaft_equilibrium_solid_enthalpy_value",
    "epcsaft_equilibrium_solid_saturation_index_value",
    "epcsaft_pressure_property",
    "epcsaft_pressure_property_first_order",
    "epcsaft_pressure_caloric",
    "epcsaft_pressure_caloric_first_order",
    "epcsaft_pure_saturation",
    "epcsaft_pure_saturation_first_order",
    "epcsaft_ionic_reference",
    "epcsaft_equilibrium_titrant_amount",
    "epcsaft_equilibrium_condition_value",
    "epcsaft_equilibrium_phase_pressure",
    "epcsaft_equilibrium_phase_volume",
    "epcsaft_equilibrium_confined_charge",
    "epcsaft_equilibrium_potential_difference",
    "epcsaft_equilibrium_titrant_amount_first_order",
    "epcsaft_equilibrium_condition_value_first_order",
    "epcsaft_equilibrium_phase_pressure_first_order",
    "epcsaft_equilibrium_phase_volume_first_order",
    "epcsaft_equilibrium_confined_charge_first_order",
    "epcsaft_equilibrium_potential_difference_first_order",
    "epcsaft_equilibrium_titrant_amount_value",
    "epcsaft_equilibrium_condition_value_value",
    "epcsaft_equilibrium_phase_pressure_value",
    "epcsaft_equilibrium_phase_volume_value",
    "epcsaft_equilibrium_confined_charge_value",
    "epcsaft_equilibrium_potential_difference_value",
    "epcsaft_phase_margin",
    "epcsaft_phase_margin_first_order",
};
static const int arities[] = {-5, -3, -4, -4, -4, -4, -5, -3, -4, -4, -4, -4, -5, -3, -4, -4, -4, -4, -7, -7, -7, -7, -3, -3, 4,
    -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -4, -6, -6};

static void record(const char *name, rfunc f, int flags, int nargs, void *info, AmplExports *ae) {
    assert(registrations < 45 && name && f && ae == &host && !info);
    assert(!strcmp(name, names[registrations]));
    assert(nargs == arities[registrations]);
    assert(flags == (FUNCADD_REAL_VALUED | FUNCADD_STRING_ARGS));
    callbacks[registrations] = f;
    ++registrations;
}

#define LAYOUT(T) printf(#T " %zu %zu\n", sizeof(T), _Alignof(T))
#define FIELD(T, field) printf(#T " " #field " %zu\n", offsetof(T, field))

int main(int argc, char **argv) {
    assert(argc == 6);
    void *lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    if (!lib) {
        fprintf(stderr, "%s\n", dlerror());
        return 1;
    }
    void (*entry)(AmplExports *) = dlsym(lib, "funcadd_ASL");
    assert(entry);

    entry(NULL);
    entry(&host);
    host.Addfunc = record;
    entry(&host);
    assert(registrations == 45);
    int map[] = {0, 1, 2, 3, 4, -1, -2, -3};
    int ion_map[] = {0, 1, -1, -2};
    const char *strings[] = {argv[2], "0", "0"};
    double q[] = {300., 1e5, .9, .05, .05};
    char dig[] = {0, 1, 1, 1, 1};
    double g[5], h[15], previous = 0;
    arglist args = {.n=8, .nr=5, .at=map, .ra=q, .sa=strings, .dig=dig, .derivs=g, .hes=h};
    for (int i = 0; i < 5; ++i) {
        if (i == 4) {
            args.n = 4;
            args.nr = 2;
            args.at = ion_map;
            strings[0] = argv[3];
        }
        g[0] = h[0] = NAN;
        g[1] = h[1] = h[2] = 9.;
        double v = callbacks[i == 4 ? 24 : 18 + i](&args);
        if (args.Errmsg) fprintf(stderr, "%s\n", args.Errmsg);
        assert(isfinite(v) && !args.Errmsg && isfinite(g[0]));
        if (i % 2) assert(v == previous && isnan(h[0]));
        else assert(isfinite(h[0]));
        assert(g[1] == 9. && h[1] == 9. && h[2] == 9.);
        previous = v;
    }
    // Water-only vapor over the same brine. Only T is live.
    const char *trial[] = {argv[5], "0"};
    arglist margin = {.n=7, .nr=5, .at=map, .ra=q, .sa=trial, .dig=dig, .derivs=g, .hes=h};
    double tau = callbacks[43](&margin);
    assert(isfinite(tau) && !margin.Errmsg && isfinite(g[0]) && isfinite(h[0]));
    double dt = g[0];
    assert(callbacks[44](&margin) == tau && !margin.Errmsg && g[0] == dt && isnan(h[0]));
    // Water/isobutanol fixture, with only the water feed live.
    int partition_map[] = {0, 1, 2, 3, 4, 5, -1, -2, -3};
    double controls[] = {298.15, 1e5, .7, .3, -.0071, 257.13};
    char fixed[] = {1, 1, 0, 1, 1, 1};
    double grad[6] = {9.}, hess[21] = {9.};
    const char *selectors[] = {argv[4], "0", "0"};
    arglist split = {.n=9, .nr=6, .at=partition_map, .ra=controls, .sa=selectors,
                     .dig=fixed, .derivs=grad, .hes=hess};
    double left = callbacks[0](&split);
    assert(!split.Errmsg && isfinite(left) && isfinite(grad[2]) && isfinite(hess[5]));
    assert(grad[0] == 9. && hess[0] == 9.);
    double slope = grad[2];
    selectors[1] = "1";
    double right = callbacks[6](&split);
    assert(!split.Errmsg && fabs(left + right - controls[2]) < 1e-10);
    assert(fabs(slope + grad[2] - 1.) < 1e-10 && isnan(hess[5]));
    grad[2] = hess[5] = 9.;
    assert(callbacks[12](&split) == right && !split.Errmsg);
    assert(grad[2] == 9. && hess[5] == 9.);
    assert(dlclose(lib) == 0);
    lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    assert(lib);
    entry = dlsym(lib, "funcadd_ASL");
    assert(entry);
    registrations = 0;
    entry(&host);
    assert(registrations == 45);
    assert(isfinite(callbacks[24](&args)) && !args.Errmsg);
    assert(dlclose(lib) == 0);

    LAYOUT(AmplExports);
    FIELD(AmplExports, StdErr);
    FIELD(AmplExports, Addfunc);
    FIELD(AmplExports, ASLdate);
    FIELD(AmplExports, FprintF);
    FIELD(AmplExports, PrintF);
    FIELD(AmplExports, SprintF);
    FIELD(AmplExports, VfprintF);
    FIELD(AmplExports, VsprintF);
    FIELD(AmplExports, Strtod);
    FIELD(AmplExports, Crypto);
    FIELD(AmplExports, asl);
    FIELD(AmplExports, AtExit);
    FIELD(AmplExports, AtReset);
    FIELD(AmplExports, Tempmem);
    FIELD(AmplExports, Add_table_handler);
    FIELD(AmplExports, Private);
    FIELD(AmplExports, Qsortv);
    FIELD(AmplExports, StdIn);
    FIELD(AmplExports, StdOut);
    FIELD(AmplExports, Clearerr);
    FIELD(AmplExports, Fclose);
    FIELD(AmplExports, Fdopen);
    FIELD(AmplExports, Feof);
    FIELD(AmplExports, Ferror);
    FIELD(AmplExports, Fflush);
    FIELD(AmplExports, Fgetc);
    FIELD(AmplExports, Fgets);
    FIELD(AmplExports, Fileno);
    FIELD(AmplExports, Fopen);
    FIELD(AmplExports, Fputc);
    FIELD(AmplExports, Fputs);
    FIELD(AmplExports, Fread);
    FIELD(AmplExports, Freopen);
    FIELD(AmplExports, Fscanf);
    FIELD(AmplExports, Fseek);
    FIELD(AmplExports, Ftell);
    FIELD(AmplExports, Fwrite);
    FIELD(AmplExports, Pclose);
    FIELD(AmplExports, Perror);
    FIELD(AmplExports, Popen);
    FIELD(AmplExports, Puts);
    FIELD(AmplExports, Rewind);
    FIELD(AmplExports, Scanf);
    FIELD(AmplExports, Setbuf);
    FIELD(AmplExports, Setvbuf);
    FIELD(AmplExports, Sscanf);
    FIELD(AmplExports, Tempnam);
    FIELD(AmplExports, Tmpfile);
    FIELD(AmplExports, Tmpnam);
    FIELD(AmplExports, Ungetc);
    FIELD(AmplExports, AI);
    FIELD(AmplExports, Getenv);
    FIELD(AmplExports, Breakfunc);
    FIELD(AmplExports, Breakarg);
    FIELD(AmplExports, SnprintF);
    FIELD(AmplExports, VsnprintF);
    FIELD(AmplExports, Addrand);
    FIELD(AmplExports, Addrandinit);
    LAYOUT(arglist);
    FIELD(arglist, n);
    FIELD(arglist, nr);
    FIELD(arglist, at);
    FIELD(arglist, ra);
    FIELD(arglist, sa);
    FIELD(arglist, derivs);
    FIELD(arglist, hes);
    FIELD(arglist, dig);
    FIELD(arglist, funcinfo);
    FIELD(arglist, AE);
    FIELD(arglist, f);
    FIELD(arglist, tva);
    FIELD(arglist, Errmsg);
    FIELD(arglist, TMI);
    FIELD(arglist, Private);
    FIELD(arglist, nin);
    FIELD(arglist, nout);
    FIELD(arglist, nsin);
    FIELD(arglist, nsout);
}
