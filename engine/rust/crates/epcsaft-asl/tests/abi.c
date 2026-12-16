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
static rfunc callbacks[5];
static const char *const names[] = {
    "epcsaft_pressure_property", "epcsaft_pressure_property_first_order",
    "epcsaft_pressure_caloric", "epcsaft_pressure_caloric_first_order",
    "epcsaft_ionic_reference"
};

static void record(const char *name, rfunc f, int flags, int nargs, void *info, AmplExports *ae) {
    assert(registrations < 5 && name && f && ae == &host && !info);
    assert(!strcmp(name, names[registrations]));
    assert(nargs == (registrations == 4 ? 4 : -7));
    assert(flags == (FUNCADD_REAL_VALUED | FUNCADD_STRING_ARGS));
    callbacks[registrations] = f;
    ++registrations;
}

#define LAYOUT(T) printf(#T " %zu %zu\n", sizeof(T), _Alignof(T))
#define FIELD(T, field) printf(#T " " #field " %zu\n", offsetof(T, field))

int main(int argc, char **argv) {
    assert(argc == 4);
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
    assert(registrations == 5);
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
        double v = callbacks[i](&args);
        if (args.Errmsg) fprintf(stderr, "%s\n", args.Errmsg);
        assert(isfinite(v) && !args.Errmsg && isfinite(g[0]));
        if (i % 2) assert(v == previous && isnan(h[0]));
        else assert(isfinite(h[0]));
        assert(g[1] == 9. && h[1] == 9. && h[2] == 9.);
        previous = v;
    }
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
