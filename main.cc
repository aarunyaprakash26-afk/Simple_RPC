#include <TApplication.h>
#include <TCanvas.h>
#include <TSystem.h>

#include <time.h>
#include <iostream>
#include <numeric>
#include <vector>

#include <fstream>
#include <iomanip>

#include "Garfield/AvalancheGrid.hh"
#include "Garfield/AvalancheMicroscopic.hh"

//#include "Garfield/ComponentParallelPlate.hh"
#include "Garfield/ComponentNeBem3d.hh"
#include "Garfield/GeometrySimple.hh"
#include "Garfield/SolidBox.hh"
#include "Garfield/SolidHole.hh"
#include "Garfield/MediumConductor.hh"
#include "Garfield/MediumPlastic.hh"
#include "Garfield/ComponentVoxel.hh"

#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/ViewSignal.hh"
#include "Garfield/ViewField.hh"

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


bool WriteDriftMap(Garfield::ComponentNeBem3d& nebem,Garfield::MediumMagboltz& gas)
{ 
  std::ofstream outfile("RPC_drift.xyz");

  if (!outfile) {std::cerr << "Cannot create RPC_drift.xyz\n";return false;}

  outfile << std::setprecision(12);

  const double dx = (XMAX - XMIN) / NX;
  const double dy = (YMAX - YMIN) / NY;
  const double dz = (ZMAX - ZMIN) / NZ;
  for (unsigned int k = 0; k < NZ; ++k) {
      const double z = ZMIN + (k + 0.5) * dz;
      for (unsigned int j = 0; j < NY; ++j) {
          const double y = YMIN + (j + 0.5) * dy;
          for (unsigned int i = 0; i < NX; ++i) {
              const double x = XMIN + (i + 0.5) * dx;
              double ex = 0.;
              double ey = 0.;
              double ez = 0.;
              double v = 0.;
              Garfield::Medium* medium = nullptr;
              int status = 0;
              nebem.ElectricField(x, y, z, ex, ey, ez, v, medium, status);
              // Region 1 = gas.
              // Region 0 = all inactive regions.
              const int region = (medium == &gas) ? 1 : 0;
              outfile << x << " " << y << " "<< z << " " << ex << " "<< ey << " " << ez << " " << v << " "<< region << "\n";
          }
      }
  }
  outfile.close();
  std::cout << "Drift field map exported.\n";

  return true;
}

bool WriteWeightingMap(Garfield::ComponentNeBem3d& nebem, const std::string& label, const std::string& filename)
{
  std::ofstream outfile(filename);
  if (!outfile){
    std::cerr << "Cannot create " << filename << '\n';
    return false;
  }
  outfile << std::setprecision(12);
  const double dx = (XMAX - XMIN) / NX;
  const double dy = (YMAX - YMIN) / NY;
  const double dz = (ZMAX - ZMIN) / NZ;
  for (unsigned int k = 0; k < NZ; ++k) {
      const double z = ZMIN + (k + 0.5) * dz;
      for (unsigned int j = 0; j < NY; ++j) {
          const double y = YMIN + (j + 0.5) * dy;
          for (unsigned int i = 0; i < NX; ++i) {
              const double x = XMIN + (i + 0.5) * dx;
              double wx = 0.;
              double wy = 0.;
              double wz = 0.;
              nebem.WeightingField( x, y, z, wx, wy, wz, label);
              const double wp = nebem.WeightingPotential(x, y, z, label);
              outfile << x << " " << y << " " << z << " " << wx << " " << wy << " "<< wz << " "<< wp << "\n";
          }
      }
  }
  outfile.close();
  std::cout << "Weighting field exported: "
            << filename << '\n';
  return true;
}

int main(int argc, char *argv[]) { 

  //solid implementation of stages by chatgpt
  const std::string mode = (argc > 1) ? argv[1] : "drift"; 
  const bool weightingMode = (mode == "weighting");
  double graphiteEpsilonR = 0.0;
  if (weightingMode) 
  {
    if (argc < 3) {
        std::cerr << "Graphite effective dielectric constant required.\n";
        return 1;
    }
    graphiteEpsilonR = std::stod(argv[2]);
  }
 if (mode != "drift" && mode != "weighting") {
    std::cerr << "Invalid mode.\n";
    std::cerr << "Usage:\n";
    std::cerr << "./main drift\n";
    std::cerr << "./main weighting <graphite_epsilon_r>\n";
    return 1;
  }

  if (weightingMode) {
    if (argc < 3) {
      std::cerr << "Graphite effective dielectric constant required.\n";
            return 1;
        }

      graphiteEpsilonR = std::stod(argv[2]);
    }

  TApplication app("app", &argc, argv);

  double xdim = 5.0;
  double ydim = 5.0;

  double mylar_halfz = 0.5*0.035;
  double window_halfz = 0.5*0.12;
  double glaverbel_halfz = 0.5*0.07;
  double gas_halfz = 0.5*0.025;


  const double graphite_thickness = 20.e-4; // 1 micron
  const double copper_thickness = 0.1;   // 10 microns

  const double graphite_halfz = 0.5 * graphite_thickness;
  const double copper_halfz = 0.5 * copper_thickness;

  const int nStrips = 1;
  const double stripWidth = 5;
  const double stripPitch = 5;
  
  MediumPlastic mylar;
  mylar.SetDielectricConstant(3.1);

  MediumPlastic window;
  window.SetDielectricConstant(6);

  MediumPlastic glaverbel;
  glaverbel.SetDielectricConstant(8);

  MediumMagboltz gas;
  gas.LoadGasFile("c2h2f4_ic4h10_sf6.gas");
  gas.Initialise(true);

  // ------------------------------------------------------------
  // Setting up calculation for electron collision rates
  // ------------------------------------------------------------

  MediumMagboltz gasRates;
  gasRates.LoadGasFile("c2h2f4_ic4h10_sf6.gas");
  gasRates.SetMaxElectronEnergy(5.);
  gasRates.EnableCrossSectionOutput();
  gasRates.Initialise(true);

  const int nLevels = gasRates.GetNumberOfLevels();

  std::cout << "Number of collision levels: "
            << nLevels << std::endl;
  std::ofstream out("collision_rates.csv");
  if (!out) {
      std::cerr << "Cannot create collision_rates.csv\n";
      return 1;
  }
  out << "Energy_eV,Total";
  for (int i = 0; i < nLevels; ++i) {
      int ngas, type;
      std::string description;
      double eloss;
      gasRates.GetLevel(
          i, ngas, type, description, eloss
      );
      out << ",Level_" << i;
  }
  out << "\n";
  const double eMax = 5.;
  const double dE = 0.1;
  for (double e = dE; e <= eMax; e += dE) {
      double total =
          gasRates.GetElectronCollisionRate(e, 0);
      out << e << "," << total;
      for (int i = 0; i < nLevels; ++i) {
          double rate =
              gasRates.GetElectronCollisionRate(e, i, 0);
          out << "," << rate;
      }
      out << "\n";
  }
  out.close();
  std::cout << "Collision rates exported!\n";  
  //--------------------------------------------

  MediumConductor graphiteConductor;
  MediumPlastic graphiteDielectric;

  if (weightingMode) {graphiteDielectric.SetDielectricConstant(graphiteEpsilonR);}
  MediumConductor copper;
  Medium* graphiteMedium = weightingMode ? static_cast<Medium*>(&graphiteDielectric) : static_cast<Medium*>(&graphiteConductor);

  double copper_strip_top_center =  5*glaverbel_halfz + 6*gas_halfz + 2*window_halfz + 2*graphite_halfz + 2*mylar_halfz + copper_halfz;
  Garfield::SolidBox copper_strip_top(0,0, copper_strip_top_center, stripPitch, stripWidth, copper_halfz);

  double mylar_top_center = 5*glaverbel_halfz + 6*gas_halfz + 2*window_halfz + 2*graphite_halfz + mylar_halfz;
  Garfield::SolidBox Mylar_top(0,0,mylar_top_center, xdim, ydim, mylar_halfz );

  double graphite_top_center = 5*glaverbel_halfz + 6*gas_halfz + 2*window_halfz +graphite_halfz;
  Garfield::SolidBox Graphite_top(0, 0, graphite_top_center, xdim, ydim, graphite_halfz);
  
  double window_top_center = 5*glaverbel_halfz + 6*gas_halfz + window_halfz;
  Garfield::SolidBox Window_top(0,0,window_top_center, xdim, ydim, window_halfz );

  double glaverbel_1_center = 4*glaverbel_halfz + 4*gas_halfz;
  Garfield::SolidBox Glaverbel_1(0,0, glaverbel_1_center, xdim, ydim, glaverbel_halfz);

  double glaverbel_2_center = 2*glaverbel_halfz + 2*gas_halfz;
  Garfield::SolidBox Glaverbel_2(0, 0, glaverbel_2_center, xdim, ydim, glaverbel_halfz);

  Garfield::SolidBox Glaverbel_3(0., 0., 0., xdim, ydim, glaverbel_halfz); //------------center

  double glaverbel_4_center =  - 2*glaverbel_halfz - 2*gas_halfz;
  Garfield::SolidBox Glaverbel_4(0, 0,glaverbel_4_center, xdim,ydim, glaverbel_halfz );

  double glaverbel_5_center = - 4*glaverbel_halfz - 4*gas_halfz;
  Garfield::SolidBox Glaverbel_5(0, 0, glaverbel_5_center,xdim, ydim, glaverbel_halfz);
  
  double window_bot_center = - 5*glaverbel_halfz - 6*gas_halfz - window_halfz;
  Garfield::SolidBox Window_bot(0, 0, window_bot_center ,xdim, ydim,window_halfz);

  double graphite_bot_center = -(5*glaverbel_halfz + 6*gas_halfz + 2*window_halfz +graphite_halfz);
  Garfield::SolidBox Graphite_bot(0, 0, graphite_bot_center, xdim, ydim, graphite_halfz);

  double mylar_bot_center =  - 5*glaverbel_halfz - 6*gas_halfz -2*window_halfz - 2*graphite_halfz - mylar_halfz;
  Garfield::SolidBox Mylar_bot(0, 0, mylar_bot_center ,xdim, ydim,mylar_halfz);

  double copper_strip_bot_center =  - 5*glaverbel_halfz - 6*gas_halfz -2*window_halfz - 2*graphite_halfz - 2*mylar_halfz - copper_halfz;
  Garfield::SolidBox copper_strip_bot(0, 0, copper_strip_bot_center, stripPitch, stripWidth, copper_halfz);


  copper_strip_bot.SetBoundaryPotential(0);
  copper_strip_bot.SetLabel("BottomElectrode");

  copper_strip_top.SetBoundaryPotential(0);
  copper_strip_top.SetLabel("TopElectrode");

  if (weightingMode){
    Graphite_top.SetBoundaryDielectric();
    Graphite_bot.SetBoundaryDielectric();
  } 
  else{
    Graphite_top.SetBoundaryPotential(-15.e3);
    Graphite_bot.SetBoundaryPotential(0.0);
  }

  Mylar_top.SetBoundaryDielectric();
  Mylar_bot.SetBoundaryDielectric();

  Window_top.SetBoundaryDielectric();
  Window_bot.SetBoundaryDielectric();

  Glaverbel_1.SetBoundaryDielectric();
  Glaverbel_2.SetBoundaryDielectric();
  Glaverbel_3.SetBoundaryDielectric();
  Glaverbel_4.SetBoundaryDielectric();
  Glaverbel_5.SetBoundaryDielectric();

  GeometrySimple geo;
  geo.SetMedium(&gas);

  geo.AddSolid(&Mylar_top, &mylar);
  geo.AddSolid(&Window_top, &window);

  geo.AddSolid(&Glaverbel_1,&glaverbel);
  geo.AddSolid(&Glaverbel_2,&glaverbel);
  geo.AddSolid(&Glaverbel_3,&glaverbel);
  geo.AddSolid(&Glaverbel_4,&glaverbel);
  geo.AddSolid(&Glaverbel_5,&glaverbel);

  geo.AddSolid(&Window_bot, &window);
  geo.AddSolid(&Mylar_bot, &mylar);

  geo.AddSolid(&Graphite_bot, graphiteMedium);
  geo.AddSolid(&Graphite_top, graphiteMedium);

  geo.AddSolid(&copper_strip_bot, &copper);
  geo.AddSolid(&copper_strip_top, &copper);

  std::cout << "\nRPC geometry constructed.\n";

  //-------------------------------------GEOMETRY TILL HERE--------------------------------

  ComponentNeBem3d nebem;

  nebem.SetGeometry(&geo);
  nebem.SetTargetElementSize(1.);
  nebem.Initialise();

  std::cout << "\nneBEM initialised, and Field obatined\n";

  if (weightingMode) {
    // Attempt both exports independently.
    const bool topOk = WriteWeightingMap(nebem, "TopElectrode", "RPC_weight_top.xyz" );
    const bool bottomOk = WriteWeightingMap( nebem, "BottomElectrode", "RPC_weight_bottom.xyz" );
    if (!topOk || !bottomOk) {
      std::cerr << "One or both weighting maps could not be generated.\n";
        return 1;
    }
    std::cout << "Both weighting maps generated successfully.\n";
  }
  else {
    if (!WriteDriftMap(nebem, gas)) { return 1;}
    std::cout << "Drift map generated successfully.\n";
  }

  return 1;
}

 /*std::ofstream outfile("RPC_FieldPotential.csv");
  outfile << "z_cm, Potential_V, Ex, Ey, Ez, Medium \n";

  int npoints = 1000;
  double zmin = -0.405;
  double zmax = -zmin;

  for(int i=0; i<npoints; i++){
    double ex =0; double ey = 0; double ez =0; double v =0;
    Medium* medium = nullptr; int status =0;

    double z = zmin +i*(zmax-zmin)/npoints;

    nebem.ElectricField(0., 0., z, ex, ey, ez, v, medium, status);

    outfile << z << "," << v << "," << ex << "," << ey << "," << ez << "," << medium << "\n";
  }
  outfile.close();

  ViewField fieldview;
  fieldview.SetComponent(&nebem);

  TCanvas* c2 = new TCanvas("c2", "Potential Profile", 800, 600);
  fieldview.SetCanvas(c2);
  fieldview.SetVoltageRange(-15000,0);
  fieldview.PlotProfile(0.0, 0.0,  -0.405, 0., 0., 0.405, "v");
  c2->Update();*/

  //---------------------------------------------NEBEM ENDS HERE----------------------------------------

  // ------------------------------------------------------------
  // IMPORT DRIFT FIELD
  // ------------------------------------------------------------

  /*ComponentVoxel driftField;

  driftField.SetMesh(NX, NY, NZ, XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX);
  if (!driftField.LoadElectricField("RPC_drift.xyz", "XYZ",true,true))
  {
    std::cerr << "Failed to load drift field.\n";
    return 1;
  }

  // Region 1 was assigned to the gas during map generation.
  driftField.SetMedium(1, &gas);
  driftField.EnableInterpolation();

  // ------------------------------------------------------------
  // IMPORT TOP WEIGHTING FIELD
  // ------------------------------------------------------------

  ComponentVoxel topWeightingField;
  topWeightingField.SetMesh( NX, NY, NZ, XMIN, XMAX, YMIN, YMAX, ZMIN, ZMAX);

  if (!topWeightingField.LoadWeightingField( "RPC_weight_top.xyz", "XYZ", true)) 
  {
    std::cerr << "Failed to load top weighting field.\n";
    return 1;
  }

  topWeightingField.EnableInterpolation();

  // ------------------------------------------------------------
  // IMPORT BOTTOM WEIGHTING FIELD
  // ------------------------------------------------------------

  ComponentVoxel bottomWeightingField;
  bottomWeightingField.SetMesh(NX, NY, NZ,XMIN, XMAX,YMIN, YMAX,ZMIN, ZMAX );

  if (!bottomWeightingField.LoadWeightingField("RPC_weight_bottom.xyz","XYZ",true)) {
    std::cerr << "Failed to load bottom weighting field.\n";
    return 1;
  }

  bottomWeightingField.EnableInterpolation();

  
  // ------------------------------------------------------------
  // SENSOR
  // ------------------------------------------------------------

  Sensor sensor;
  // Physical drift field.
  sensor.AddComponent(&driftField);

  // Weighting fields.
  sensor.AddElectrode(&topWeightingField,"TopElectrode");
  sensor.AddElectrode(&bottomWeightingField,"BottomElectrode");
  


  const std::size_t nTimeBins = 200; //the sensor time window
  const double tmin = 0.;
  const double tmax = 4;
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
  avalgrid.SetGrid(XMIN, XMAX, NX, YMIN, YMAX, NY, ZMIN, ZMAX, NZ);

  clock_t start = clock();

  const double z0 = 0.41;

  track.NewTrack(0, 0, z0, 0, 0, 0, -1);
  for(const auto &cluster : track.GetClusters()){
    for(const auto &electron : cluster.electrons){
      avalMicroscopic.AvalancheElectron(electron.x, electron.y, electron.z, electron.t, 1.0, 0., 0., 0.);
      avalgrid.AddElectrons(&avalMicroscopic);
    }
  }

  avalgrid.StartGridAvalanche();
  double duration = (clock() - start) / (double)CLOCKS_PER_SEC;

  //--------------------------------------------SIMULATION DONE-----------------------------------------------

  std::cout << "Simulation duration: " << duration << " s\n";

  // PLOTTING RESULTS

  sensor.ExportSignal("TopElectrode", "Signal_top.csv");
  sensor.ExportSignal("BottomElectrode", "Signal_bot.csv");

  // Plot induced current.
  ViewSignal signalView;
  signalView.SetSensor(&sensor);

  TCanvas* cSignal_top = new TCanvas("cSignal", "Induced Current", 800, 600);
  signalView.SetCanvas(cSignal_top);
  signalView.SetLabelY("Induced current [fC/ns]");
  signalView.PlotSignal("TopElectrode");

  TCanvas* cSignal_bot = new TCanvas("cSignal", " Top Induced Current", 800, 600);
  signalView.SetCanvas(cSignal_bot);
  signalView.SetLabelY(" Bottom Induced current [fC/ns]");
  signalView.PlotSignal("BottomElectrode");


  // Integrate the signal to obtain induced charge.
  sensor.IntegrateSignal("TopElectrode");
  sensor.IntegrateSignal("BottomElectrode");

  // Export the integrated charge.
  sensor.ExportSignal("TopElectrode", "Charge_top.csv");
  sensor.ExportSignal("BottomElectrode", "Charge_bot.csv");

  // Plot induced charge.
  TCanvas* cCharge_top = new TCanvas("cCharge_top", " Top Induced Charge", 800, 600);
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
}*/

