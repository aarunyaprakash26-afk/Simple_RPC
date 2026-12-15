#ifndef ACTIONINITIALIZATION_HH
#define ACTIONINITIALIZATION_HH

#include "G4VUserActionInitialization.hh"
#include "PrimaryGenerator.hh"

class ActionInitialization : public G4VUserActionInitialization
{
public:
    ActionInitialization();
    ~ActionInitialization();

    virtual void BuildForMaster() const;
    virtual void Build() const;

};

#endif
//now the role of this is that the pimrarygenerator.cc cannot be directly fed into main
//so this comes to do that -->why?

