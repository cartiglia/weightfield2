#include "WFGUI.h"

// Run the Weightfield2 GUI from the ROOT prompt:
//   make lib        (builds libWeightfield.so)
//   root -l run_wf.C
void run_wf() {
    if (gSystem->Load("libWeightfield.so") < 0) {
        printf("libWeightfield.so not found: build it first with 'make lib'\n");
        return;
    }

    // Creiamo la GUI ma NON chiamiamo app->Run() qui dentro
    // perché lo gestiremo dall'interprete
    new WFGUI(gClient->GetRoot(), 800, 600, gApplication);
    printf("--- Weightfield Caricato ---\n");
}