#include <iostream>

//These are again all headers in the Geant4 main file include (.../geant4-install/include/Geant4) that are needed to do all of the req stuff
#include "G4RunManager.hh"
#include "G4MTRunManager.hh"
#include "G4UImanager.hh"
#include "G4VisManager.hh"
#include "G4VisExecutive.hh"
#include "G4UIExecutive.hh"

//so these are teh headers for the src files that we will be using
#include "PhysicsList.hh"
#include "DetectorConstruction.hh"
#include "ActionInitialization.hh"

int main(int argc, char** argv)
{
    //So this is setting up the instance of the toolkits: RunManager, and UI Executive
    G4UIExecutive *ui = new G4UIExecutive(argc, argv);
    G4MTRunManager *runManager = new G4MTRunManager;

    //This sets up the classes PhysicsList, DetectorConstruction, ActionInitialization, and the primary generator
    runManager->SetUserInitialization(new PhysicsList());
    runManager->SetUserInitialization(new DetectorConstruction());
    runManager->SetUserInitialization(new ActionInitialization());
    

    runManager->Initialize();

    G4VisManager *visManager = new G4VisExecutive(argc, argv);
    visManager->Initialise();
    
    G4UImanager *UIManager = G4UImanager::GetUIpointer();

    UIManager->ApplyCommand("/control/execute vis.mac");

    ui->SessionStart();

    return 0;
}
