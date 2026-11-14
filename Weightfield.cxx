#include "WFGUI.h"
#include "TSystem.h"

int main(int argc, char **argv)
{
	// Weightfield uses paths relative to its installation directory
	// (sensors/data/, Geant_Vin.root, ...). Change the working directory to
	// the location of the executable so it can be launched from anywhere.
	TString exe(argv[0]);
	if (!exe.Contains('/')) {
		// invoked via PATH: resolve the full location
		const char* found = gSystem->Which(gSystem->Getenv("PATH"), exe.Data());
		if (found) exe = found;
	}
	if (exe.Contains('/')) {
		TString dir = gSystem->GetDirName(exe);
		if (gSystem->ChangeDirectory(dir))
			std::cout << "Working directory: " << gSystem->WorkingDirectory() << std::endl;
	}

	TApplication *theApp = new TApplication("App", &argc, argv);
	new WFGUI(gClient->GetRoot(), 1000, 1000, theApp);
	theApp->Run();

	delete theApp;

	return 0;
}
