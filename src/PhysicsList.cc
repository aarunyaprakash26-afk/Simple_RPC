#include "PhysicsList.hh"

PhysicsList::PhysicsList(){
    //Em Physics
    RegisterPhysics(new G4EmStandardPhysics());
}

PhysicsList::~PhysicsList(){

}