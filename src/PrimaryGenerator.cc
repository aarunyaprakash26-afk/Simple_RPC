#include "PrimaryGenerator.hh"
#include "Randomize.hh"

PrimaryGenerator::PrimaryGenerator()
{
    fParticleGun = new G4ParticleGun(1);

    //particle position
    G4double x = -0.5 * m;
    G4double y = 0. * m;
    G4double z = 0. * m;

    G4ThreeVector pos(x,y,z);

    //direction

    
    G4double px = 0.1;
    G4double py = 0;
    G4double pz = 0;

    G4ThreeVector mom(px, py, pz);

    //particle type
    G4ParticleTable *particletable = G4ParticleTable::GetParticleTable();
    G4ParticleDefinition *particle = particletable->FindParticle("mu-");

    fParticleGun->SetParticleDefinition(particle);
    fParticleGun->SetParticleMomentum(mom);
    fParticleGun->SetParticleEnergy(4*GeV);
}

PrimaryGenerator::~PrimaryGenerator(){
    delete fParticleGun;
}

void PrimaryGenerator::GeneratePrimaries(G4Event *anEvent)
{
    G4double x0 = -0.5 * m;
    G4double y0 = (G4UniformRand()) * 20. * cm;
    G4double z0 = (G4UniformRand()) * 20. * cm;

    fParticleGun->SetParticlePosition(G4ThreeVector(x0, y0, z0));

    fParticleGun->GeneratePrimaryVertex(anEvent);
}