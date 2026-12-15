 #include "DetectorConstruction.hh"

DetectorConstruction::DetectorConstruction()
{  
}

DetectorConstruction::~DetectorConstruction()
{  
}

G4VPhysicalVolume *DetectorConstruction::Construct(){
    G4bool checkoverlaps = true;

    G4NistManager *nist = G4NistManager::Instance();
    G4Material *worldmat = nist->FindOrBuildMaterial("G4_Galactic");

    G4double worldx = 1.0*m;
    G4double worldy = 1.*m;
    G4double worldz = 1.*m;

    //-----------------------this is for world---------------------------------------------------------------------------------------------------------------
    G4Box *solidWorld = new G4Box("World", 0.5*worldx, 0.5*worldy, 0.5*worldz);

    G4LogicalVolume *logicWorld = new G4LogicalVolume(solidWorld, worldmat, "World");
    
    G4VPhysicalVolume *phyWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld, "World", nullptr, false, 0, checkoverlaps);

    //-----------------------this is for glass plates---------------------------------------------------------------- 
    G4Material *glass = nist->FindOrBuildMaterial("G4_SILICON_DIOXIDE");

    G4double glassplatex = 1.*cm;
    G4double glassplatey = 2*25.*cm;
    G4double glassplatez = 2*25.*cm;

    G4Box *fglass = new G4Box("Front glass", glassplatex, glassplatey, glassplatez);
    G4Box *bglass = new G4Box("Back glass", glassplatex, glassplatey, glassplatez);
        
    G4LogicalVolume *logicfglass = new G4LogicalVolume(fglass, glass, "Front glass");
    G4LogicalVolume *logicbglass = new G4LogicalVolume(bglass, glass, "Back glass");
        
    G4VPhysicalVolume *phyfglass = new G4PVPlacement(nullptr, G4ThreeVector(11*mm, 0, 0), logicfglass, "Front glass", logicWorld, false, 0, checkoverlaps);
    G4VPhysicalVolume *phybglass = new G4PVPlacement(nullptr, G4ThreeVector(-11*mm, 0, 0), logicbglass, "Back glass", logicWorld, false, 0, checkoverlaps);

    //--------------------------------------------------------------------okay nows the gas to fill in the rpc--------------------------------------------------

    G4double temp = 293.15 * kelvin;
    G4double pressure = 1.0 * atmosphere;

    G4double densitySF6 = 6.52*kg/m3;
    G4double densityIC4H10 =2.53*kg/m3; 
    G4double densityr134a = 4.3*kg/m3;

    G4Material* sf6 = new G4Material("SF6", densitySF6, 2, kStateGas, temp, pressure);
    sf6->AddElement(nist->FindOrBuildElement("S"), 1);
    sf6->AddElement(nist->FindOrBuildElement("F"), 6);  

    G4Material* ic4h10 = new G4Material("iC4H10", densityIC4H10, 2, kStateGas, temp, pressure);
    ic4h10->AddElement(nist->FindOrBuildElement("C"), 4);
    ic4h10->AddElement(nist->FindOrBuildElement("H"), 10);

    G4Material* r134a = new G4Material("C2H2F4", densityr134a, 3, kStateGas, temp, pressure);
    r134a->AddElement(nist->FindOrBuildElement("C"), 2);
    r134a->AddElement(nist->FindOrBuildElement("H"), 2);
    r134a->AddElement(nist->FindOrBuildElement("F"), 4);

    G4Material* rpc_gas = new G4Material("RPC_gas",4.407*mg/cm3,3);
    rpc_gas->AddMaterial(sf6, 0.3*perCent);
    rpc_gas->AddMaterial(ic4h10, 4.5*perCent);
    rpc_gas->AddMaterial(r134a, 95.2*perCent);

    G4Box *gas = new G4Box("Gas", 1*mm, glassplatey, glassplatez);

    G4LogicalVolume *logicgas = new G4LogicalVolume(gas,rpc_gas, "Gas" );

    G4VPhysicalVolume *phygas = new G4PVPlacement(nullptr, G4ThreeVector(), logicgas, "Gas", logicWorld, false, 0, checkoverlaps);

    return phyWorld;
}
