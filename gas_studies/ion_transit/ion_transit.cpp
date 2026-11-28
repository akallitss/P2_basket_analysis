// ion_transit.cpp -- Garfield++: avalanche and ion transit in the P2 amplification gap (stage 54).
//
// Parallel-plate gap: pad (anode, 0 V, readout) at y = 0, mesh at y = g with -V.
// One electron enters just below the mesh; Magboltz microscopic avalanche (Penning transfer, default
// r = 0.40 for Ar/iC4H10), then every ion is drifted to the mesh with AvalancheMC and the mobility table
// given on the command line. The induced current on the pad is written separately for electrons and ions,
// with the ion start heights and the gains.
//
// usage: ion_transit <out_prefix> <mobility_file> [V=430] [gap_um=150] [n_aval=20] [penning_r=0.40] [ion_stride=1]
//   ion_stride k > 1 drifts every k-th ion with weight k (uniform field: the shape is unchanged).
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "Garfield/AvalancheMC.hh"
#include "Garfield/AvalancheMicroscopic.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/Random.hh"
#include "Garfield/Sensor.hh"

using namespace Garfield;

int main(int argc, char* argv[]) {
  if (argc < 3) {
    std::cerr << "usage: ion_transit <out_prefix> <mobility_file> [V] [gap_um] [n_aval] [penning_r] [ion_stride]\n";
    return 1;
  }
  const std::string out = argv[1];
  const std::string mobFile = argv[2];
  const double V = argc > 3 ? atof(argv[3]) : 430.;
  const double gap = (argc > 4 ? atof(argv[4]) : 150.) * 1.e-4;   // cm
  const int nAval = argc > 5 ? atoi(argv[5]) : 20;
  const double rP = argc > 6 ? atof(argv[6]) : 0.40;
  const int stride = argc > 7 ? atoi(argv[7]) : 1;

  MediumMagboltz gas("ar", 95., "ic4h10", 5.);
  gas.SetTemperature(293.15);
  gas.SetPressure(760.);
  gas.EnablePenningTransfer(rP, 0.);
  gas.Initialise(true);
  if (!gas.LoadIonMobility(mobFile)) {
    std::cerr << "cannot load " << mobFile << "\n";
    return 1;
  }
  const double E = V / gap;
  double vx, vy, vz;
  gas.IonVelocity(0., E, 0., 0., 0., 0., vx, vy, vz);
  const double vion = std::abs(vy);   // cm/ns
  std::printf("E = %.1f V/cm, ion velocity %.4e cm/ns, mobility %.3f cm2/Vs, transit(full gap) %.1f ns\n", E, vion,
              vion * 1.e9 / E, gap / vion);

  ComponentAnalyticField cmp;
  cmp.SetMedium(&gas);
  cmp.AddPlaneY(0., 0., "pad");
  cmp.AddPlaneY(gap, -V, "mesh");
  cmp.AddReadout("pad");

  Sensor sensor;
  sensor.AddComponent(&cmp);
  sensor.AddElectrode(&cmp, "pad");
  const double tStep = 0.5;
  const int nBins = 2400;   // 1200 ns
  sensor.SetTimeWindow(0., tStep, nBins);
  sensor.SetArea(-0.5, -0.001, -0.5, 0.5, gap + 0.001, 0.5);

  AvalancheMicroscopic aval(&sensor);
  aval.EnableSignalCalculation();
  AvalancheMC drift(&sensor);
  drift.EnableSignalCalculation();
  drift.SetDistanceSteps(1.e-4);
  drift.EnableDiffusion(false);

  std::vector<double> sE(nBins, 0.), sI(nBins, 0.);
  std::ofstream fy(out + "_ion_start.csv");
  fy << "aval,y_um,t_ns\n";
  std::ofstream fg(out + "_gain.csv");
  fg << "aval,ne,ni\n";
  for (int k = 0; k < nAval; ++k) {
    sensor.ClearSignal();
    aval.AvalancheElectron(0., gap - 2.e-4, 0., 0., 0.1, 0., -1., 0.);
    int ne = 0, ni = 0;
    aval.GetAvalancheSize(ne, ni);
    fg << k << "," << ne << "," << ni << "\n";
    for (int b = 0; b < nBins; ++b) sE[b] += sensor.GetElectronSignal("pad", b);
    sensor.ClearSignal();
    const std::size_t nEnd = aval.GetNumberOfElectronEndpoints();
    for (std::size_t j = 0; j < nEnd; ++j) {
      double x0, y0, z0, t0, e0, x1, y1, z1, t1, e1;
      int status;
      aval.GetElectronEndpoint(j, x0, y0, z0, t0, e0, x1, y1, z1, t1, e1, status);
      if (j == 0) continue;                       // the primary electron has no ion partner
      if (j % 50 == 0) fy << k << "," << y0 * 1.e4 << "," << t0 << "\n";
      if (stride > 1 && (j % stride) != 0) continue;
      drift.DriftIon(x0, y0, z0, t0, stride);
    }
    for (int b = 0; b < nBins; ++b) sI[b] += sensor.GetIonSignal("pad", b);
    std::printf("aval %d: ne %d ni %d\n", k, ne, ni);
    std::fflush(stdout);
  }
  std::ofstream fs(out + "_signal.csv");
  fs << "t_ns,i_electron,i_ion\n";
  for (int b = 0; b < nBins; ++b) fs << (b + 0.5) * tStep << "," << sE[b] / nAval << "," << sI[b] / nAval << "\n";
  std::ofstream fm(out + "_meta.txt");
  fm << "V " << V << "\ngap_cm " << gap << "\nE_Vcm " << E << "\nvion_cm_ns " << vion << "\nmobility_cm2_Vs "
     << vion * 1.e9 / E << "\npenning_r " << rP << "\nmobility_file " << mobFile << "\nn_aval " << nAval << "\n";
  return 0;
}
