
#include <TApplication.h>
#include <TCanvas.h>
#include <TSystem.h>

#include <time.h>
#include <iostream>
#include <numeric>
#include <vector>
#include <string>

#include "AvalancheGridRPC.hh"
#include "Garfield/AvalancheMicroscopic.hh"

#include "Garfield/ComponentVoxel.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/ViewSignal.hh"

using namespace Garfield;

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
   // gas.SetMaxElectronEnergy(2.e3);  //setting max energy for avalanche simulation
    gas.Initialise(true);


    ComponentVoxel driftField;
    driftField.SetMesh(NX, NY, NZ, XMIN, XMAX,YMIN, YMAX, ZMIN, ZMAX);
    if (!driftField.LoadElectricField("RPC_drift.xyz", "XYZ", true, true)) {
        std::cerr << "Failed to load drift field.\n";
        return 1;
    }
    // Region 1 was assigned to the gas during map generation.
    driftField.SetMedium(1, &gas);
    driftField.EnableInterpolation();


    ComponentVoxel topWeightingField;
    topWeightingField.SetMesh( NX, NY, NZ, XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX );
    if (!topWeightingField.LoadWeightingField("RPC_weight_top.xyz", "XYZ", true)) {
        std::cerr << "Failed to load top weighting field.\n";
        return 1;
    }
    topWeightingField.EnableInterpolation();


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
    const std::size_t nTimeBins = 1000;
    const double tmin = 0.;
    const double tmax = 5.;
    const double tstep = (tmax - tmin) / nTimeBins;
    sensor.SetTimeWindow(tmin, tstep, nTimeBins);

    //Currently our error lies that drift velcoity cannot be obtained -> seeing how if transever components are non-negligible
    double ex, ey, ez;
    double bx,by, bz;
    bx = by = bz = 0;
    double vx, vy, vz;
    Medium* medium = nullptr;
    int status;
    std::vector<double> zTest = {0.2428, 0.2263, 0.1512, 0.0533,-0.0485, -0.1335, -0.2354};
    std::vector<double> yTest = {0, -5};
    for (double z : zTest) {
        for(double y: yTest){
            sensor.ElectricField(0., 0., z, ex, ey, ez,medium, status);
            if (medium) {
                medium->ElectronVelocity(ex, ey, ez, bx, by, bz, vx, vy, vz);
            }
        std::cout << "\nz = " << z << " cm\n";
        std::cout << "y = " << y << " cm\n";
        std::cout << "E = (" << ex << ", " << ey << ", " << ez << ") V/cm\n";
        std::cout << "v = (" << vx << ", " << vy << ", " << vz << ") cm/ns\n";
        std::cout << "Status = " << status << "\n";
        }
    }


    TrackHeed track;
    track.SetSensor(&sensor);
    track.SetParticle("pion");
    track.SetEnergy(7.e9);
    track.CrossInactiveMedia(true);

    AvalancheMicroscopic avalMicroscopic(&sensor);
    const double tMaxWindow = 0.1;
    avalMicroscopic.SetTimeWindow(1, 1+tMaxWindow);

    AvalancheGrid avalgrid(&sensor);
    avalgrid.SetGrid( XMIN, XMAX, NX, YMIN, YMAX, NY, ZMIN, ZMAX, NZ);
    //avalgrid.EnableDebugging();

    clock_t start = clock();
    const double z0 = 0.245; //starts at top gas gap
    track.NewTrack(0, 0, z0, 1., 0, 0, -1);

    
    int total_ne=0;
    int ne_grid=0;
    for (const auto& cluster : track.GetClusters()) {
        for (const auto& electron : cluster.electrons) {
            avalMicroscopic.AvalancheElectron(electron.x,electron.y,electron.z,electron.t,0.1,0.,0.,0.);
            int ne;
            int ni;
            avalMicroscopic.GetAvalancheSize(ne, ni);
            total_ne += ne;
            
            int nEndpoints = avalMicroscopic.GetNumberOfElectronEndpoints();
            for (int i = 0; i < nEndpoints; ++i) {
                double x0, y0, z0, t0, e0;
                double x1, y1, z1, t1, e1;
                int status;
                avalMicroscopic.GetElectronEndpoint( i, x0, y0, z0, t0, e0, x1, y1, z1, t1, e1, status);
                std::cout <<"\n";
                std::cout << "Electron " << i << " | Initial: (" << x0 << ", " << y0 << ", " << z0 << ")" << " | Final: (" << x1 << ", " << y1 << ", " << z1 << ")" << " | t = " << t1 << " | Status = " << status << std::endl;
            }
            avalgrid.AddElectrons(&avalMicroscopic);
        }
    }

    std::cout << "The number of electrons in the Avalanche are = " << total_ne << std::endl;

    avalgrid.StartGridAvalanche();
    ne_grid = avalgrid.GetAmountOfStartingElectrons();
    std::cout << "The number of electrons being passed to the Grid = " << ne_grid << std::endl;

    if( abs(ne_grid - total_ne) ==0){
        std::cerr << "ERROR: The number of electrons are not the same!" << "\n";
        return 1;
    }


    //avalgrid.StartGridAvalanche();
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
