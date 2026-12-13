
#include <TApplication.h>
#include <TCanvas.h>
#include <TSystem.h>

#include <time.h>
#include <iostream>
#include <numeric>
#include <vector>
#include <string>

#include "Garfield/AvalancheGrid.hh"
#include "Garfield/AvalancheMicroscopic.hh"

#include "Garfield/ComponentVoxel.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/ViewSignal.hh"

using namespace Garfield;


// ------------------------------------------------------------
// FIELD MAP GRID
// ------------------------------------------------------------

constexpr unsigned int NX = 2;
constexpr unsigned int NY = 2;
constexpr unsigned int NZ = 8400;

constexpr double XMIN = -5.0;
constexpr double XMAX =  5.0;

constexpr double YMIN = -5.0;
constexpr double YMAX =  5.0;

constexpr double ZMIN = -0.42;
constexpr double ZMAX =  0.42;



int main(int argc, char* argv[])
{
    TApplication app("app", &argc, argv);


    MediumMagboltz gas;
    gas.LoadGasFile("c2h2f4_ic4h10_sf6.gas");
    gas.SetMaxElectronEnergy(2.e3);  //setting max energy for avalanche simulation
    gas.Initialise(true);


    // --------------------------------------------------------
    // IMPORT DRIFT FIELD
    // --------------------------------------------------------

    ComponentVoxel driftField;

    driftField.SetMesh(NX, NY, NZ, XMIN, XMAX,YMIN, YMAX,ZMIN, ZMAX);

    if (!driftField.LoadElectricField("RPC_drift.xyz", "XYZ", true, true)) {
        std::cerr << "Failed to load drift field.\n";
        return 1;
    }

    // Region 1 was assigned to the gas during map generation.
    driftField.SetMedium(1, &gas);
    driftField.EnableInterpolation();

    // --------------------------------------------------------
    // IMPORT TOP WEIGHTING FIELD
    // --------------------------------------------------------

    ComponentVoxel topWeightingField;

    topWeightingField.SetMesh( NX, NY, NZ, XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX );

    if (!topWeightingField.LoadWeightingField("RPC_weight_top.xyz", "XYZ", true)) {
        std::cerr << "Failed to load top weighting field.\n";
        return 1;
    }

    topWeightingField.EnableInterpolation();


    // --------------------------------------------------------
    // IMPORT BOTTOM WEIGHTING FIELD
    // --------------------------------------------------------

    ComponentVoxel bottomWeightingField;

    bottomWeightingField.SetMesh(NX, NY, NZ,XMIN, XMAX,YMIN, YMAX,ZMIN, ZMAX );

    if (!bottomWeightingField.LoadWeightingField("RPC_weight_bottom.xyz", "XYZ", true)) {
        std::cerr << "Failed to load bottom weighting field.\n";
        return 1;
    }

    bottomWeightingField.EnableInterpolation();

    Sensor sensor;
    sensor.AddComponent(&driftField);     // Physical drift field.
    sensor.AddElectrode(&topWeightingField, "TopElectrode"); //Weighting Fields
    sensor.AddElectrode(&bottomWeightingField, "BottomElectrode");
    const std::size_t nTimeBins = 200;
    const double tmin = 0.;
    const double tmax = 4.;
    const double tstep = (tmax - tmin) / nTimeBins;
    sensor.SetTimeWindow(tmin, tstep, nTimeBins);

    TrackHeed track;
    track.SetSensor(&sensor);
    track.SetParticle("mu-");
    track.SetEnergy(4.e9);
    track.CrossInactiveMedia(true);

    AvalancheMicroscopic avalMicroscopic;
    avalMicroscopic.SetSensor(&sensor);
    const double tMaxWindow = 0.1;
    avalMicroscopic.SetTimeWindow(0., tMaxWindow);
    avalMicroscopic.EnableSignalCalculation();

    AvalancheGrid avalgrid;
    avalgrid.SetSensor(&sensor);
    avalgrid.SetGrid( XMIN, XMAX, NX, YMIN, YMAX, NY, ZMIN, ZMAX, NZ);


    // --------------------------------------------------------
    // SIMULATION
    // --------------------------------------------------------

    clock_t start = clock();
    const double z0 = 0.245; //starts at top gas gap
    track.NewTrack(0, 0, z0,0, 0, 0, -1);

    for (const auto& cluster : track.GetClusters()) {
        for (const auto& electron : cluster.electrons) {
            avalMicroscopic.AvalancheElectron(electron.x,electron.y,electron.z,electron.t,1.0,0.,0.,0.);

            avalgrid.AddElectrons(&avalMicroscopic);
        }
    }

    avalgrid.StartGridAvalanche();
    double duration =(clock() - start) / (double)CLOCKS_PER_SEC;

    std::cout << "Simulation duration: " << duration << " s\n";

    // PLOTING

    sensor.ExportSignal("TopElectrode", "Signal_top.csv");
    sensor.ExportSignal("BottomElectrode", "Signal_bot.csv");

    ViewSignal signalView;
    signalView.SetSensor(&sensor);

    TCanvas* cSignal_top = new TCanvas("cSignal_top", "Top Induced Current", 800, 600);
    signalView.SetCanvas(cSignal_top);
    signalView.SetLabelY("Induced current [fC/ns]");
    signalView.PlotSignal("TopElectrode");


    TCanvas* cSignal_bot = new TCanvas( "cSignal_bot", "Bottom Induced Current", 800, 600);
    signalView.SetCanvas(cSignal_bot);
    signalView.SetLabelY("Induced current [fC/ns]");
    signalView.PlotSignal("BottomElectrode");


    sensor.IntegrateSignal("TopElectrode");
    sensor.IntegrateSignal("BottomElectrode");
    sensor.ExportSignal( "TopElectrode", "Charge_top.csv");
    sensor.ExportSignal("BottomElectrode", "Charge_bot.csv");

    TCanvas* cCharge_top = new TCanvas("cCharge_top", "Top Induced Charge", 800, 600);
    signalView.SetCanvas(cCharge_top);
    signalView.SetLabelY("Induced charge [fC]");
    signalView.PlotSignal("TopElectrode");


    TCanvas* cCharge_bot = new TCanvas("cCharge_bot", "Bottom Induced Charge", 800, 600);
    signalView.SetCanvas(cCharge_bot);
    signalView.SetLabelY("Induced charge [fC]");
    signalView.PlotSignal("BottomElectrode");

    cSignal_top->Update();
    cSignal_bot->Update();

    cCharge_top->Update();
    cCharge_bot->Update();

    app.Run(true);

    return 0;
}
