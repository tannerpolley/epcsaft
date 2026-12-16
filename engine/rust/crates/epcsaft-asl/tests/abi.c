#define NO_STDIO1
#define No_AE_redefs
#include "funcadd.h"
#include <assert.h>
#include <dlfcn.h>
#include <stddef.h>
#include <stdio.h>

static int registrations;

static void record(const char *name, rfunc f, int flags, int nargs, void *info, AmplExports *ae) {
    assert(name && f && ae && !info);
    assert(flags == (FUNCADD_REAL_VALUED | FUNCADD_STRING_ARGS));
    (void)nargs;
    ++registrations;
}

#define LAYOUT(T) printf(#T " %zu %zu\n", sizeof(T), _Alignof(T))
#define FIELD(T, field) printf(#T " " #field " %zu\n", offsetof(T, field))

int main(int argc, char **argv) {
    assert(argc == 2);
    void *lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    if (!lib) {
        fprintf(stderr, "%s\n", dlerror());
        return 1;
    }
    void (*entry)(AmplExports *) = dlsym(lib, "funcadd_ASL");
    assert(entry);
    AmplExports host = {0};
    entry(NULL);
    entry(&host);
    host.Addfunc = record;
    entry(&host);
    assert(registrations == 0);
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
