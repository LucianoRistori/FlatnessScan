//
// Build:  clang++ -std=c++17 flatnessScan.cpp Points.cpp `root-config --cflags --libs` -o flatnessScan
//
//------------------------------------------------------------------------------
// File: flatnessScan.cpp
//
// Description:
//   This program analyzes a set of 3D points representing measured surface
//   coordinates and evaluates the "flatness" of the surface by fitting an
//   optimal 3D plane to the ensemble of points and histogramming their
//   deviations from that best-fit plane.
//
//   The program performs the following steps:
//     1. Reads a text file containing one point per line. Each line is expected
//        to contain four values: an integer point index followed by the
//        X, Y, and Z coordinates in millimeters.
//     2. Stores the coordinates in a vector of Point objects (see Points.h).
//     3. Uses the ROOT Minuit2 minimizer to determine the parameters (ax, ay, az)
//        of the best-fit plane defined by the equation:
//
//             ax * X + ay * Y + az * (Z + offset) = 1
//
//        minimizing the total χ² = Σ [ (ax*X + ay*Y + az*(Z+offset) - 1)² / (ax²+ay²+az²) ]
//
//     3b. Fits a second plane -- the ASME Y14.5 "minimum zone" plane -- by
//        minimizing the peak-to-valley span of the same residuals instead of
//        their sum of squares. This is the standard engineering definition
//        of flatness: the distance between the two parallel planes of
//        minimum separation that contain all the measured points.
//     4. Computes the resulting χ², standard deviation, and plane normal
//        normalization (|a| and 1/|a|), and prints them to the console.
//     5. Fills ROOT histograms for each coordinate (X, Y, Z) and for the
//        deviation of each point from the fitted plane.
//     6. Produces a 2D scatter plot of Y vs. X and displays all histograms
//        and the scatter plot in interactive ROOT canvases.
//     7. Detects whether the data lie on a regular (Nx × Ny) grid. If so,
//        constructs a 2D “flatness map” histogram colored by deviation from
//        the fitted plane. If not, draws instead a colored point map: one
//        marker per measured point at its (X, Y), colored by its deviation,
//        with the same color-scale legend.
//     8. Writes all histograms and the TGraph to an output ROOT file
//        ("output.root") and displays all results.
//
// Input:
//   A text file (e.g. "points.csv") with four columns per line:
//       index,  X,  Y,  Z
//
// Output:
//   - Console summary of fit results (χ², plane coefficients, flatness),
//     mirrored into a matching ".log" text file alongside the ROOT output.
//   - ROOT file (histograms and scatter plots) plus the matching ".log" file.
//   - PDF snapshot of the deviations-from-fit histogram ("..._deviations.pdf").
//   - PDF snapshot of the 2D flatness color map, with its color-scale legend
//     ("..._flatnessMap.pdf"; a binned color map when the (X,Y) points form
//     a regular grid, otherwise a map of colored points).
//   - One-page presentation-ready summary image ("..._summary.png", 16:9)
//     combining the best-fit plane residual RMS, the GD&T ASME Y14.5
//     flatness result, the deviations histogram, and the 2D color map with
//     its legend -- meant to be dropped straight into a PowerPoint or
//     Keynote slide.
//   - ROOT canvases displaying coordinate distributions and residuals.
//   - Unless an explicit output name is given, each run gets its own fresh
//     subfolder named after the input file, with a sequential number on the
//     FOLDER (not the files): "myPoints.csv" -> "myPoints_1/myPoints.root"
//     + "myPoints_1/myPoints.log" + "myPoints_1/myPoints_deviations.pdf"
//     + "myPoints_1/myPoints_flatnessMap.pdf" + "myPoints_1/myPoints_summary.png"
//     on the first run, "myPoints_2/..." on the next, and so on.
//
// Usage example:
//   $ ./flatnessScan my_points.csv
//
// Dependencies:
//   - ROOT framework (TFile, TH1D, TH2D, TGraph, TCanvas, TApplication, Minimizer)
//   - Points.h / Points.cpp for reading input data
//   - GridFinder.h for grid detection
//
// Author: Luciano Ristori
// Version: taken from Git at build time (see Makefile / README)
// Date: October 2025
//------------------------------------------------------------------------------

// Version strings are injected by the Makefile from `git describe` of this
// repository and of ../common. Fallbacks apply only when building without
// the Makefile (e.g. the one-line clang++ command at the top of this file).
#ifndef FLATNESSSCAN_GIT_VERSION
#define FLATNESSSCAN_GIT_VERSION "unknown"
#endif
#ifndef COMMON_GIT_VERSION
#define COMMON_GIT_VERSION "unknown"
#endif


// ROOT and standard headers
#include <iostream>
#include <fstream>
#include <sstream>
#include <streambuf>
#include <string>
#include <vector>
#include <cstdlib>
#include <limits>
#include <iomanip>
#include <cmath>
#include <filesystem>
#include <algorithm>
#include <set>

#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TPaveText.h"
#include "TLatex.h"
#include "TBox.h"
#include "TApplication.h"
#include "TROOT.h"
#include "TGraph.h"
#include "TStyle.h"
#include "TColor.h"
#include "TGraph2D.h"
#include "TMarker.h"
#include "TDirectory.h"
#include <cctype>
#include <map>
#include <numeric>

#include "Math/Minimizer.h"
#include "Math/Factory.h"
#include "Math/Functor.h"

#include "Points.h"
#include "GridFinder.h"



using std::cout;
using std::endl;
using std::vector;

std::vector<double> X, Y, Z;
double offset = 400.0;

#include <cstdlib>
#include <stdexcept>



//------------------------------------------------------------------------------
// Helper classes for formatted console output
//------------------------------------------------------------------------------

class ScientificPrecision {
public:
    ScientificPrecision(std::ostream& os, int precision)
        : os_(os), old_precision_(os.precision()), old_flags_(os.flags()) {
        os_ << std::scientific << std::setprecision(precision);
    }
    ~ScientificPrecision() {
        os_.precision(old_precision_);
        os_.flags(old_flags_);
    }
private:
    std::ostream& os_;
    std::streamsize old_precision_;
    std::ios_base::fmtflags old_flags_;
};

class FloatingPointPrecision {
public:
    FloatingPointPrecision(std::ostream& os, int precision)
        : os_(os), old_precision_(os.precision()) {
        os_ << std::setprecision(precision);
    }
    ~FloatingPointPrecision() {
        os_.precision(old_precision_);
    }
private:
    std::ostream& os_;
    std::streamsize old_precision_;
};

//------------------------------------------------------------------------------
// TeeBuf: a streambuf that duplicates every character written to it into two
// underlying streambufs. Used to mirror std::cout / std::cerr into a log
// file in addition to the console, without touching every individual
// cout/cerr statement elsewhere in the program.
//------------------------------------------------------------------------------

class TeeBuf : public std::streambuf {
public:
    TeeBuf(std::streambuf* sb1, std::streambuf* sb2) : sb1_(sb1), sb2_(sb2) {}
protected:
    int overflow(int c) override {
        if (c == EOF) return !EOF;
        int r1 = sb1_->sputc(static_cast<char>(c));
        int r2 = sb2_->sputc(static_cast<char>(c));
        return (r1 == EOF || r2 == EOF) ? EOF : c;
    }
    int sync() override {
        int r1 = sb1_->pubsync();
        int r2 = sb2_->pubsync();
        return (r1 == 0 && r2 == 0) ? 0 : -1;
    }
private:
    std::streambuf* sb1_;
    std::streambuf* sb2_;
};

//------------------------------------------------------------------------------
// χ² Function for plane fitting (least-squares plane)
//------------------------------------------------------------------------------

double chi2Func(const double *x) {
    double ax = x[0], ay = x[1], az = x[2];
    double chi2 = 0.0;

    for (size_t i = 0; i < X.size(); ++i) {
        double delta = ax*X[i] + ay*Y[i] + az*(Z[i] + offset) - 1.0;
        chi2 += delta * delta / (ax*ax + ay*ay + az*az);
    }
    return chi2;
}

//------------------------------------------------------------------------------
// Minimum-zone (Chebyshev) objective for the standard ASME Y14.5 flatness
// definition. For a candidate plane, this is the peak-to-valley span of the
// signed perpendicular distances of all points from that plane. Minimizing
// this over the plane parameters finds the orientation for which the two
// parallel planes containing all the points are closest together; that
// minimum separation is the reported flatness value.
//------------------------------------------------------------------------------

double minimaxFunc(const double *x) {
    double ax = x[0], ay = x[1], az = x[2];
    double moda = std::sqrt(ax*ax + ay*ay + az*az);
    if (moda < 1e-12) return std::numeric_limits<double>::max();

    double dmax = std::numeric_limits<double>::lowest();
    double dmin = std::numeric_limits<double>::max();
    for (size_t i = 0; i < X.size(); ++i) {
        double delta = (ax*X[i] + ay*Y[i] + az*(Z[i] + offset) - 1.0) / moda;
        if (delta > dmax) dmax = delta;
        if (delta < dmin) dmin = delta;
    }
    return dmax - dmin;
}

//------------------------------------------------------------------------------
// Bin width for the Z and deviation histograms, chosen from the data range:
// about 100 bins across the plotted range, rounded to a 1-2-5 sequence
// (0.1, 0.2, 0.5, 1, 2, 5 microns), and limited to between 0.1 micron
// (the resolution of the Z readout) and 5 microns (the old fixed value,
// still used for wide distributions such as the planks).
//------------------------------------------------------------------------------

double niceBinWidth(double span) {
    const double minWidth = 0.0001;  // mm (0.1 micron)
    const double maxWidth = 0.005;   // mm (5 microns)
    double raw = span / 100.0;
    if (!(raw > 0)) return maxWidth;
    double p = std::pow(10.0, std::floor(std::log10(raw)));
    double f = raw / p;
    double nice = (f <= 1.0) ? 1.0 : (f <= 2.0) ? 2.0 : (f <= 5.0) ? 5.0 : 10.0;
    return std::min(maxWidth, std::max(minWidth, nice * p));
}

//------------------------------------------------------------------------------
// Module regions (--modules)
//
// The geometry file (default: modules_L1.txt in the source folder; see
// MODULES_DEFAULT_FILE in the Makefile) has two kinds of lines, plus blank
// lines and '#' comments:
//
//   face   <top|bottom>  X0  Y0  YSIGN
//       maps scan (x, y) to drawing (X, Y):  X = x + X0,  Y = Y0 + YSIGN * y
//   module <top|bottom>  <name>  X1 Y1  X2 Y2  X3 Y3  X4 Y4
//       drawing coordinates [mm] of the module's 4 mounting holes
//
// The region of a module is the bounding rectangle of its 4 holes, taken
// into scan coordinates. The face (top or bottom) is taken from the input
// file name, which must contain "top" or "bottom" (case-insensitive).
//------------------------------------------------------------------------------

#ifndef MODULES_DEFAULT_FILE
#define MODULES_DEFAULT_FILE "modules_L1.txt"
#endif

struct FaceMap { double x0 = 0, y0 = 0, ysign = 1; };
struct ModuleDef { std::string face, name; double hx[4], hy[4]; };
struct ModuleGeometry {
    std::map<std::string, FaceMap> faces;
    std::vector<ModuleDef> modules;
};
struct ModuleRegion { std::string name; double xMin, xMax, yMin, yMax; };

static std::string toLower(std::string t) {
    for (auto &c : t) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    return t;
}

// Reads the geometry file; on error prints a message and returns false.
bool loadModuleGeometry(const std::string &path, ModuleGeometry &g) {
    std::ifstream in(path);
    if (!in) { std::cerr << "Error: cannot open module geometry file \"" << path << "\"\n"; return false; }
    std::string line; int lineNo = 0;
    while (std::getline(in, line)) {
        ++lineNo;
        size_t hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        std::istringstream ss(line);
        std::string kind;
        if (!(ss >> kind)) continue;
        kind = toLower(kind);
        if (kind == "face") {
            std::string f; FaceMap fm;
            if (!(ss >> f >> fm.x0 >> fm.y0 >> fm.ysign) || (fm.ysign != 1 && fm.ysign != -1)) {
                std::cerr << "Error: " << path << " line " << lineNo << ": expected 'face <top|bottom> X0 Y0 +1|-1'\n";
                return false;
            }
            g.faces[toLower(f)] = fm;
        } else if (kind == "module") {
            ModuleDef m;
            ss >> m.face >> m.name;
            bool ok = !m.name.empty();
            for (int i = 0; i < 4 && ok; ++i) ok = static_cast<bool>(ss >> m.hx[i] >> m.hy[i]);
            if (!ok) {
                std::cerr << "Error: " << path << " line " << lineNo << ": expected 'module <top|bottom> <name> X1 Y1 X2 Y2 X3 Y3 X4 Y4'\n";
                return false;
            }
            m.face = toLower(m.face);
            g.modules.push_back(m);
        } else {
            std::cerr << "Error: " << path << " line " << lineNo << ": unknown keyword '" << kind << "'\n";
            return false;
        }
    }
    return true;
}

// Bounding rectangle of the module's 4 holes, in scan coordinates.
ModuleRegion moduleRegion(const ModuleDef &m, const FaceMap &fm) {
    ModuleRegion r{m.name, std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest(),
                   std::numeric_limits<double>::max(), std::numeric_limits<double>::lowest()};
    for (int i = 0; i < 4; ++i) {
        double x = m.hx[i] - fm.x0;
        double y = (m.hy[i] - fm.y0) / fm.ysign;
        r.xMin = std::min(r.xMin, x); r.xMax = std::max(r.xMax, x);
        r.yMin = std::min(r.yMin, y); r.yMax = std::max(r.yMax, y);
    }
    return r;
}

//------------------------------------------------------------------------------
// Result of one surface analysis (the full scan, or one module region).
//------------------------------------------------------------------------------

struct SurfaceResult {
    size_t nPoints = 0;
    double sigmaUm = 0;      // RMS of residuals from the least-squares plane [µm]
    double flatnessUm = 0;   // ASME Y14.5 minimum-zone flatness [µm]
    std::vector<TH1D*> hists;
    TGraph *g2 = nullptr;
    TH2D *hZ = nullptr;
    std::string deviationsPdfPath, flatnessMapPdfPath, summaryPngPath;
};

//------------------------------------------------------------------------------
// analyzeSurface: the complete flatness analysis of one set of points --
// least-squares plane, ASME minimum-zone flatness, histograms, flatness map,
// PDF snapshots and the summary slide (steps 3 to 8b below). Called once
// for the full scan and, with --modules, once more for each module region.
//
//   outDir   folder for the PDF/PNG outputs
//   outBase  base name of those files (e.g. "Layer1P01TopScan_..." or
//            "Layer1P01TopScan_..._M2"); also used in the summary title
//   sfx      suffix for ROOT canvas names ("" for the full scan, "_M2" ...),
//            so canvases of different regions do not replace each other
//   dir      ROOT directory the histograms and graphs are written into
//------------------------------------------------------------------------------

SurfaceResult analyzeSurface(const std::vector<Point>& points,
                             const std::string& outDir,
                             const std::string& outBase,
                             const std::string& sfx,
                             TDirectory *dir) {
    const int n = 3;
    X.clear(); Y.clear(); Z.clear();
    for (auto &p : points) {
        X.push_back(p.coords[0]);
        Y.push_back(p.coords[1]);
        Z.push_back(p.coords[2]);
    }


    // 3. Fit a 3D plane using Minuit2 (least-squares plane)

    cout << "\nFitting 3D plane..." << endl;
    ROOT::Math::Minimizer* min =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "");

    min->SetMaxFunctionCalls(1000000);
    min->SetMaxIterations(1000);
    min->SetTolerance(0.001);
    min->SetPrintLevel(0);

    ROOT::Math::Functor f(&chi2Func, 3);
    double step[3] = {0.001, 0.001, 0.001};
    double variable[3] = {0.0, 0.0, 1.0 / offset};
    min->SetFunction(f);

    min->SetVariable(0, "ax", variable[0], step[0]);
    min->SetVariable(1, "ay", variable[1], step[1]);
    min->SetVariable(2, "az", variable[2], step[2]);
    min->Minimize();

    const double *res = min->X();
    const double *err = min->Errors();

    double ax = res[0], ay = res[1], az = res[2];
    double ax_e = err[0], ay_e = err[1], az_e = err[2];
    double minChi2 = min->MinValue();

    {
        ScientificPrecision sp(cout, 2);
        cout << "\n----------------------------------\n";
        cout << "  Plane fit summary\n";
        cout << "  ax = " << ax << " ± " << ax_e << "\n";
        cout << "  ay = " << ay << " ± " << ay_e << "\n";
        cout << "  az = " << az << " ± " << az_e << "\n";
    }

    {
        FloatingPointPrecision fpp(cout, 4);
        cout << "  σ = " << 1000. * sqrt(minChi2 / X.size()) << " µm\n";
        cout << "----------------------------------\n";
    }

    double moda = sqrt(ax*ax + ay*ay + az*az);
    double invModa = 1.0 / moda;
    cout << "\n|a| = " << moda << "   1/|a| = " << invModa << " [mm]" << endl;
    cout << "Offset: " << offset << " [mm]" << endl;

    // 3b. Fit the ASME Y14.5 "minimum zone" plane and report the standard
    //     flatness value. This is a second, independent minimization of the
    //     same three plane parameters, seeded from the least-squares result,
    //     but minimizing the peak-to-valley span of the residuals instead of
    //     their sum of squares. No plots are produced for this -- the result
    //     is a single number, printed to the console (and, via the tee above,
    //     to the log file).

    cout << "\nFitting minimum-zone plane (ASME Y14.5 flatness definition)..." << endl;
    ROOT::Math::Minimizer* minMZ =
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Simplex");

    minMZ->SetMaxFunctionCalls(1000000);
    minMZ->SetMaxIterations(1000);
    minMZ->SetTolerance(0.001);
    minMZ->SetPrintLevel(0);

    ROOT::Math::Functor fMZ(&minimaxFunc, 3);
    double stepMZ[3]     = {0.0001, 0.0001, 0.0001};
    double variableMZ[3] = {ax, ay, az};   // seed from the least-squares plane
    minMZ->SetFunction(fMZ);

    minMZ->SetVariable(0, "ax", variableMZ[0], stepMZ[0]);
    minMZ->SetVariable(1, "ay", variableMZ[1], stepMZ[1]);
    minMZ->SetVariable(2, "az", variableMZ[2], stepMZ[2]);
    minMZ->Minimize();

    double flatness = minMZ->MinValue();  // peak-to-valley span at the optimum [mm]

    {
        FloatingPointPrecision fpp(cout, 4);
        cout << "\n----------------------------------\n";
        cout << "  Flatness (ASME Y14.5 minimum-zone method)\n";
        cout << "  Flatness = " << flatness << " mm  (" << flatness * 1000.0 << " µm)\n";
        cout << "----------------------------------\n";
    }

    // 4. Determine coordinate ranges

    std::vector<double> mins(n, std::numeric_limits<double>::max());
    std::vector<double> maxs(n, std::numeric_limits<double>::lowest());
    for (const auto &p : points)
        for (int i = 0; i < n; ++i) {
            if (p.coords[i] < mins[i]) mins[i] = p.coords[i];
            if (p.coords[i] > maxs[i]) maxs[i] = p.coords[i];
        }

    cout << "ranges done" << endl;

    // Precompute the fit residuals (perpendicular distance of each point
    // from the best-fit plane) up front, and their own min/max. The
    // deviations histogram below is sized from THIS range, not from the
    // Z coordinate's own range: Z can sit far from zero (e.g. a CMM
    // reading around 6-7 mm), while the residuals are tiny deviations
    // centered near zero, so reusing the Z axis range left every residual
    // landing outside it -- a histogram that was 100% underflow.
    std::vector<double> devVals;
    devVals.reserve(points.size());
    double devMin = std::numeric_limits<double>::max();
    double devMax = std::numeric_limits<double>::lowest();
    for (const auto &p : points) {
        double d = (ax*p.coords[0] + ay*p.coords[1] + az*(p.coords[2] + offset) - 1.0) * invModa;
        devVals.push_back(d);
        if (d < devMin) devMin = d;
        if (d > devMax) devMax = d;
    }

	// 5. Create histograms for X, Y, Z, and residuals
	//    → Provides coordinate distributions and flatness residuals for visualization

    dir->cd();

    std::vector<TH1D*> hists;

    cout << "n = " << n << endl;

    // Bin width for the X and Y histograms is 1 micron (formula below).
    // The Z-coordinate and residual/deviation histograms use niceBinWidth(),
    // which adapts to the spread of the data (0.1 to 5 microns per bin).

    for (int i = 0; i < n; ++i) {
        double min = mins[i], max = maxs[i];
        if (min == max) { min -= 0.5; max += 0.5; }
        double margin = 0.5 * (max - min);
        int nBins = static_cast<int>((max - min + 2 * margin) * 1000 + 0.5);
        if (i == 2) {
            double zBinWidth = niceBinWidth(max - min + 2 * margin);
            nBins = std::max(1, static_cast<int>((max - min + 2 * margin) / zBinWidth + 0.5));
        }

        std::string hname, htitle, xaxis;

        if (i == 0) { hname = "hX"; htitle = "X Coordinate Distribution"; xaxis = "X [mm]"; }
        else if (i == 1) { hname = "hY"; htitle = "Y Coordinate Distribution"; xaxis = "Y [mm]"; }
        else if (i == 2) { hname = "hZ"; htitle = "Z Coordinate Distribution"; xaxis = "Z [mm]"; }
        else { hname = "hCoord" + std::to_string(i + 1); htitle = "Coordinate " + std::to_string(i + 1); xaxis = "Value"; }

        auto *h = new TH1D(hname.c_str(), htitle.c_str(),
                           nBins, min - margin, max + margin);
        h->GetXaxis()->SetTitle(xaxis.c_str());
        h->GetYaxis()->SetTitle("Counts");
        hists.push_back(h);

		// For Z coordinate (i == 2), also create a second histogram to
    	// store residuals (deviations from the fitted 3D plane) -- using
    	// their OWN range (devMin/devMax, computed above), not the Z
    	// coordinate's range used for "h" above: the two are unrelated
    	// quantities and can sit nowhere near each other numerically.
        if (i == 2) {
            double devMinL = devMin, devMaxL = devMax;
            if (devMinL == devMaxL) { devMinL -= 0.5; devMaxL += 0.5; }
            double devMargin = 0.5 * (devMaxL - devMinL);
            double devBinWidth = niceBinWidth(devMaxL - devMinL + 2 * devMargin);
            int nBinsDev = std::max(1, static_cast<int>((devMaxL - devMinL + 2 * devMargin) / devBinWidth + 0.5));
            cout << "Deviation histogram bin width: " << devBinWidth * 1000.0 << " µm" << endl;
            auto *hDev = new TH1D("hDeviations", "Deviations from 3D Plane Fit",
                                  nBinsDev, devMinL - devMargin, devMaxL + devMargin);
            hDev->GetXaxis()->SetTitle("Residual [mm]");
            hDev->GetYaxis()->SetTitle("Counts");
            hists.push_back(hDev);
        }
    }

    cout << "histograms done" << endl;

    for (size_t idx = 0; idx < points.size(); ++idx) {
        const auto &p = points[idx];
        for (int i = 0; i < n; ++i)
            hists[i]->Fill(p.coords[i]);
        	hists[3]->Fill(devVals[idx]);
    }

    // write code version to histogram file

    // (code-version tags are written once, by main(), at the top of the file)

    for (auto h : hists) h->Write();

    // 6. 2D Scatter plot of Y vs X

    TGraph* g2 = new TGraph(points.size());
    for (size_t i = 0; i < points.size(); ++i)
    g2->SetPoint(i, points[i].coords[0], points[i].coords[1]);
    g2->SetName("g2_xy");
    g2->SetTitle("Y vs X");
    g2->Write();

    // 7. Flatness color map if grid is regular

    std::vector<std::pair<double,double>> xy;
    xy.reserve(points.size());
    for (const auto &p : points)
        xy.emplace_back(p.coords[0], p.coords[1]);

    // Analyze (X, Y) points to determine if they form a regular Nx×Ny grid.
	// If yes, create a color-coded 2D histogram of Z values — the "flatness map".

    auto grid = GridFinder::analyze(xy);
    TH2D *hZ = nullptr;

    // Grid cells that actually received at least one point -- GridFinder
    // only requires the overall set of X's and set of Y's to be evenly
    // spaced (see GridFinder.h), NOT that every row/column is complete, so
    // a ragged/triangular scan shape is accepted and the Nx x Ny bounding
    // box below will contain cells nothing ever landed in. Declared here
    // (rather than inside the "if" block below, where the fill loop lives)
    // so both places that draw hZ -- the standalone map and the summary
    // slide -- can mark those cells the same way.
    std::set<std::pair<int,int>> measuredCells;

    // Paint every un-measured cell solid black, on top of whatever hZ's own
    // "COLZ" draw already put there. hZ leaves those cells at their default
    // content of 0, which (now that the map is colored by deviation, not
    // raw Z) sits in the middle of the real color scale -- indistinguishable
    // from "measured and genuinely flat" without this. Must be called with
    // the correct pad already current (cd()'d) and after hZ->Draw("COLZ").
    auto drawUnmeasuredMask = [&]() {
        if (!hZ) return;
        for (int ix = 0; ix < grid.Nx; ++ix) {
            for (int iy = 0; iy < grid.Ny; ++iy) {
                if (measuredCells.count({ix, iy})) continue;
                double x1 = grid.xMin + (ix - 0.5) * grid.dx;
                double x2 = grid.xMin + (ix + 0.5) * grid.dx;
                double y1 = grid.yMin + (iy - 0.5) * grid.dy;
                double y2 = grid.yMin + (iy + 0.5) * grid.dy;
                TBox *box = new TBox(x1, y1, x2, y2);
                box->SetFillColor(kBlack);
                box->SetFillStyle(1001);
                box->SetLineWidth(0);
                box->Draw("same");
            }
        }
    };

    if (grid.regularX && grid.regularY) {
        // Color-code by DEVIATION from the fitted plane (devVals, computed
        // above), not by the raw Z coordinate -- a "flatness map" should
        // show how far each point sits from the reference plane, and the
        // raw Z coordinate carries whatever baseline the CMM measured from
        // (which can be far from zero), unrelated to that.
        hZ = new TH2D("hZMap", "Flatness Map;X [mm];Y [mm];Deviation [mm]",
                      grid.Nx, grid.xMin - grid.dx/2, grid.xMax + grid.dx/2,
                      grid.Ny, grid.yMin - grid.dy/2, grid.yMax + grid.dy/2);

        std::map<std::pair<int,int>, std::vector<double>> bins;

        for (size_t i = 0; i < points.size(); ++i) {
            const auto& p = points[i];
            int ix = static_cast<int>(std::round((p.coords[0] - grid.xMin) / grid.dx));
            int iy = static_cast<int>(std::round((p.coords[1] - grid.yMin) / grid.dy));
            bins[{ix, iy}].push_back(devVals[i]);
            measuredCells.insert({ix, iy});
        }

        for (const auto& [idx, zs] : bins) {
            double zmean = std::accumulate(zs.begin(), zs.end(), 0.0) / zs.size();
            hZ->SetBinContent(idx.first + 1, idx.second + 1, zmean);
        }
		hZ->SetStats(0);  // disables stats box for this histogram
        hZ->Write();
    } else {
        std::cerr << "Warning: points are not on a regular grid — drawing a colored point map instead of the grid flatness map.\n";
    }

    // 7b. Colored point map -- ONLY when no regular grid was found (hZ is
    //     null). Each measured point is drawn as a marker at its (X, Y)
    //     position, colored by its deviation from the fitted plane, with
    //     the same palette and color-scale legend as the grid map.
    //
    //     hPts is a 1x1 TH2D used only as a frame: it carries the axis
    //     ranges and titles, and its minimum/maximum/contour levels define
    //     the color scale of the legend that "COLZ" draws. The
    //     markers are colored with exactly the same level -> color mapping
    //     ROOT uses for "COLZ", so markers and legend always agree.
    TH2D *hPts = nullptr;
    TGraph2D *gDev = nullptr;   // (X, Y, deviation) of every point, saved to the ROOT file
    double mapXmin = 0, mapXmax = 0, mapYmin = 0, mapYmax = 0;  // map plot extent [mm]

    if (hZ) {
        mapXmin = grid.xMin - grid.dx/2;  mapXmax = grid.xMax + grid.dx/2;
        mapYmin = grid.yMin - grid.dy/2;  mapYmax = grid.yMax + grid.dy/2;
    } else {
        double xr = maxs[0] - mins[0], yr = maxs[1] - mins[1];
        if (xr <= 0) xr = 1.0;
        if (yr <= 0) yr = 1.0;
        const double padFrac = 0.04;  // small margin so edge markers aren't cut in half
        mapXmin = mins[0] - padFrac * xr;  mapXmax = maxs[0] + padFrac * xr;
        mapYmin = mins[1] - padFrac * yr;  mapYmax = maxs[1] + padFrac * yr;

        hPts = new TH2D("hPointMap", "Flatness Map (measured points);X [mm];Y [mm];Deviation [mm]",
                        1, mapXmin, mapXmax, 1, mapYmin, mapYmax);
        hPts->SetDirectory(nullptr);
        hPts->SetStats(0);
        double zlo = devMin, zhi = devMax;
        if (zlo == zhi) { zlo -= 0.001; zhi += 0.001; }
        hPts->SetMinimum(zlo);
        hPts->SetMaximum(zhi);
        hPts->SetContour(gStyle->GetNumberContours());
        hPts->SetBinContent(1, 1, zlo - 1000.0 * (zhi - zlo));  // below range: not painted

        gDev = new TGraph2D(static_cast<int>(points.size()));
        gDev->SetName("gDevMap");
        gDev->SetTitle("Deviation from fitted plane;X [mm];Y [mm];Deviation [mm]");
        for (size_t i = 0; i < points.size(); ++i)
            gDev->SetPoint(static_cast<int>(i), points[i].coords[0], points[i].coords[1], devVals[i]);
        gDev->SetDirectory(nullptr);
        dir->cd();
        gDev->Write();
    }
    double mapXrange = mapXmax - mapXmin;
    double mapYrange = mapYmax - mapYmin;

    // Draws the colored point map into the CURRENT pad (cd() to it first,
    // and set its margins before calling). markerSize is in ROOT units.
    auto drawPointMap = [&](double markerSize) {
        if (!hPts) return;
        hPts->GetXaxis()->SetTitleOffset(1.2);
        hPts->GetYaxis()->SetTitleOffset(1.6);
        // "COLZ" draws the axes plus the color-scale legend. The single
        // bin holds a value below the color-scale minimum (set below), so
        // ROOT leaves it unpainted and the plot area stays white.
        hPts->Draw("COLZ");

        const int nColors = gStyle->GetNumberOfColors();
        const int nLevels = hPts->GetContour();
        const double zlo = hPts->GetMinimum(), zhi = hPts->GetMaximum();
        for (size_t i = 0; i < points.size(); ++i) {
            int level = static_cast<int>((devVals[i] - zlo) / (zhi - zlo) * nLevels);
            level = std::max(0, std::min(nLevels - 1, level));
            int colorIndex = static_cast<int>((level + 0.99) * nColors / nLevels);
            colorIndex = std::max(0, std::min(nColors - 1, colorIndex));
            TMarker *m = new TMarker(points[i].coords[0], points[i].coords[1], 20);
            m->SetMarkerColor(gStyle->GetColorPalette(colorIndex));
            m->SetMarkerSize(markerSize);
            m->Draw();
        }
        gPad->RedrawAxis();
    };

    // 8. Display results
    int canvasWidth = 800, canvasHeight = 600;

    std::string deviationsPdfPath, flatnessMapPdfPath;

    for (size_t i = 0; i < hists.size(); ++i) {
        std::string cname = "cHist_" + std::to_string(i + 1) + sfx;
        TCanvas *c = new TCanvas(cname.c_str(), hists[i]->GetTitle(), 50 + i * 30, 50 + i * 30,
                                 canvasWidth, canvasHeight);
        c->Connect("Closed()", "TApplication", gApplication, "Terminate()");
        hists[i]->Draw();
        c->Update();

        // Save a PDF snapshot of the deviations-from-fit histogram.
        if (std::string(hists[i]->GetName()) == "hDeviations") {
            deviationsPdfPath = outDir + outBase + "_deviations.pdf";
            c->SaveAs(deviationsPdfPath.c_str());
        }
    }

    TCanvas *c2 = new TCanvas(("c2" + sfx).c_str(), "2D Scatter (Y vs X)", 900, 150, 700, 600);
    c2->Connect("Closed()", "TApplication", gApplication, "Terminate()");
    g2->SetMarkerStyle(20);
    g2->SetMarkerSize(0.8);
    g2->SetMarkerColor(kBlack);
    g2->Draw("AP");
    c2->Update();

    // Standalone flatness map: the grid color map (hZ) when the points are
    // on a regular grid, otherwise the colored point map (hPts).
    if (hZ || hPts) {


    // Grid map: aspect from the grid extent, exactly as before.
    // Point map: aspect from the plotted X/Y extent.
    double xrange = hZ ? (grid.xMax - grid.xMin) : mapXrange;
	double yrange = hZ ? (grid.yMax - grid.yMin) : mapYrange;

	int width = 800;
	int height = 800;

	if(xrange > yrange) height = static_cast<int>(width * yrange/xrange);
		else            width = static_cast<int>(height * xrange/yrange);

	TCanvas *cMap = new TCanvas(("cMap" + sfx).c_str(),"Flatness Map",
                            1650,150,width,height);



        //TCanvas *cMap = new TCanvas("cMap", "Flatness Map", 1650, 150, 800, 650);
        gStyle->SetPalette(kBird);
        cMap->SetLeftMargin(0.15);
        cMap->SetRightMargin(0.18);
        cMap->SetBottomMargin(0.12);
        cMap->SetTopMargin(0.08);
        gPad->SetFixedAspectRatio();

        if (hZ) {
            hZ->SetStats(0);
            hZ->GetXaxis()->SetTitleOffset(1.2);
            hZ->GetYaxis()->SetTitleOffset(1.6);
            hZ->Draw("COLZ");
            drawUnmeasuredMask();
        } else {
            drawPointMap(1.0);
        }
        cMap->Update();

        // Save a PDF snapshot of the 2D flatness map, including its color
        // legend (drawn by "COLZ" for the grid map, or by drawPointMap()).
        flatnessMapPdfPath = outDir + outBase + "_flatnessMap.pdf";
        cMap->SaveAs(flatnessMapPdfPath.c_str());

        dir->cd();
    	cMap->Write("cMap");
	}

	//------------------------------------------------------------------------------
	// 8b. One-page summary slide -- the key results in a single image sized
	//     for a presentation (16:9), ready to drop into PowerPoint or Keynote:
	//       - best-fit plane residual RMS
	//       - GD&T ASME Y14.5 flatness result
	//       - deviations-from-fit histogram
	//       - 2D flatness color map with its legend
	//     Saved as a PNG (a plain raster image imports cleanly into both
	//     PowerPoint and Keynote with no conversion surprises) at a
	//     resolution well above screen size so text and plots stay crisp.
	//------------------------------------------------------------------------------
	{
		std::string summaryPngPath = outDir + outBase + "_summary.png";

		TCanvas *cSummary = new TCanvas(("cSummary" + sfx).c_str(), "FlatnessScan Summary", 1900, 100, 1920, 1080);
		cSummary->SetFillColor(kWhite);
		cSummary->cd();

		// Shared left margin: the title, the histogram, and the map all line
		// up against this same left edge.
		const double leftNdc = 0.03;

		// --- Title: a single left-aligned line along the very top. Text
		//     uses a "precision 3" ROOT font (the trailing "3" in 63/43
		//     below), which is a FIXED PIXEL SIZE independent of pad size --
		//     unlike the previous TPaveText auto-fit boxes, this makes the
		//     size directly and predictably tunable (just edit the pixel
		//     numbers below), which is what "reduce it by ~2 points" needs.
		//
		// Note: these strings are drawn on the ROOT canvas itself, not
		// printed to the terminal, so they use ROOT's own "#name" text-symbol
		// codes (#sigma, #mum, ...) instead of raw UTF-8 characters -- ROOT's
		// text rendering does not reliably interpret multi-byte UTF-8 and
		// mangles it. Plain std::cout output elsewhere in this program is
		// unaffected and keeps using the real UTF-8 characters, which render
		// correctly in a terminal.
		// Heap-allocated (not a stack local): cSummary stays open for
		// interactive viewing during the GUI event loop below and may get
		// repainted, so anything added to its pads must outlive this block --
		// same reasoning as every other ROOT primitive in this file, which is
		// why none of them are ever explicitly deleted.
		TLatex *latTitle = new TLatex();
		latTitle->SetNDC();
		latTitle->SetTextFont(63);   // Helvetica bold, fixed pixel size
		latTitle->SetTextSize(30);   // px -- reduced from the previous auto-fit size
		latTitle->SetTextAlign(13);  // left, top
		latTitle->DrawLatex(leftNdc, 0.985, ("FlatnessScan Summary  --  " + outBase).c_str());

		// --- Deviations-from-fit histogram, left-aligned under the title. ---
		const double histX1 = leftNdc, histX2 = leftNdc + 0.40;
		const double histRowY1 = 0.46, histRowY2 = 0.93;

		TPad *padDev = new TPad("padDev", "padDev", histX1, histRowY1, histX2, histRowY2);
		padDev->SetFillColor(kWhite);
		padDev->Draw();
		padDev->cd();
		for (auto h : hists) {
			if (std::string(h->GetName()) == "hDeviations") {
				h->Draw();
				break;
			}
		}

		cSummary->cd();

		// --- Results text, immediately to the right of the histogram, in a
		//     smaller fixed pixel size than the title. ---
		std::ostringstream ossRms, ossFlat;
		ossRms.setf(std::ios::fixed);   ossRms   << std::setprecision(2);
		ossFlat.setf(std::ios::fixed);  ossFlat  << std::setprecision(2);
		ossRms  << "Best-fit plane residual RMS (#sigma):  " << (1000.0 * sqrt(minChi2 / X.size())) << " #mum";
		ossFlat << "GD&T ASME Y14.5 Flatness:  " << (flatness * 1000.0) << " #mum";

		const double resultsX = histX2 + 0.03;

		TLatex *latRms = new TLatex();
		latRms->SetNDC();
		latRms->SetTextFont(43);   // Helvetica regular, fixed pixel size
		latRms->SetTextSize(20);  // px -- smaller than the title
		latRms->SetTextAlign(12); // left, vcenter
		latRms->DrawLatex(resultsX, 0.72, ossRms.str().c_str());

		TLatex *latFlat = new TLatex();
		latFlat->SetNDC();
		latFlat->SetTextFont(43);
		latFlat->SetTextSize(20);
		latFlat->SetTextAlign(12);
		latFlat->DrawLatex(resultsX, 0.64, ossFlat.str().c_str());

		cSummary->cd();

		// --- 2D flatness color map with its legend, stacked below the
		//     histogram and left-aligned to the same left edge. Unlike the
		//     histogram, this plot's aspect ratio carries real information
		//     (it mirrors the physical X/Y extent of the scanned surface),
		//     so instead of just filling its allotted region it is sized to
		//     match the data's (xrange / yrange) aspect ratio -- exactly
		//     like the standalone flatness-map PDF above -- then placed flush
		//     against the left border and vertically centered within the
		//     region below the histogram. When the points do not form a
		//     regular grid, the colored point map is drawn here instead. The freed-up vertical space from shrinking the
		//     title block above goes entirely into this region and the
		//     histogram row above, growing both by the same proportion so
		//     their relative sizing and alignment stay the same as before.
		if (hZ || hPts) {
			const double canvasWpx = 1920.0, canvasHpx = 1080.0;
			// Region reserved for the map: left-aligned, bottom 46% of the canvas.
			const double regionY1Ndc = 0.0, regionY2Ndc = 0.46;
			const double regionWpx = canvasWpx;  // available width to fit within
			const double regionHpx = (regionY2Ndc - regionY1Ndc) * canvasHpx;

			double aspXrange = hZ ? (grid.xMax - grid.xMin) : mapXrange;
			double aspYrange = hZ ? (grid.yMax - grid.yMin) : mapYrange;
			double dataAspect = aspXrange / aspYrange;  // width / height

			// "Contain" fit: shrink to the region's width or height,
			// whichever binds first, preserving dataAspect exactly.
			const double fitMargin = 0.92;  // small margin so it doesn't touch the region's edges
			double availWpx = regionWpx * fitMargin;
			double availHpx = regionHpx * fitMargin;
			double mapWpx, mapHpx;
			if (availWpx / availHpx > dataAspect) {
				mapHpx = availHpx;
				mapWpx = availHpx * dataAspect;
			} else {
				mapWpx = availWpx;
				mapHpx = availWpx / dataAspect;
			}

			// Flush against the left border (not centered), vertically
			// centered within the reserved region, then converted back to
			// NDC coordinates on the full canvas.
			double mapX1px = leftNdc * canvasWpx;
			double mapY1px = regionY1Ndc * canvasHpx + (regionHpx - mapHpx) / 2.0;

			double padX1 = mapX1px / canvasWpx;
			double padX2 = (mapX1px + mapWpx) / canvasWpx;
			double padY1 = mapY1px / canvasHpx;
			double padY2 = (mapY1px + mapHpx) / canvasHpx;

			TPad *padMap = new TPad("padMap", "padMap", padX1, padY1, padX2, padY2);
			padMap->SetFillColor(kWhite);
			padMap->Draw();
			padMap->cd();
			padMap->SetLeftMargin(0.15);
			padMap->SetRightMargin(0.18);
			padMap->SetBottomMargin(0.12);
			padMap->SetTopMargin(0.08);
			gPad->SetFixedAspectRatio();
			if (hZ) {
				hZ->Draw("COLZ");
				drawUnmeasuredMask();
			} else {
				drawPointMap(0.9);
			}
		} else {
			cSummary->cd();
			TLatex *latNoMap = new TLatex();
			latNoMap->SetNDC();
			latNoMap->SetTextFont(43);
			latNoMap->SetTextSize(20);
			latNoMap->SetTextAlign(12);
			latNoMap->DrawLatex(leftNdc, 0.23, "No regular grid -- flatness map unavailable");
		}

		cSummary->cd();
		cSummary->Update();
		cSummary->SaveAs(summaryPngPath.c_str());
		std::cout << "Summary slide (PNG) written to " << summaryPngPath << std::endl;
	}

    SurfaceResult r;
    r.nPoints = points.size();
    r.sigmaUm = 1000.0 * sqrt(minChi2 / X.size());
    r.flatnessUm = flatness * 1000.0;
    r.hists = hists;
    r.g2 = g2;
    r.hZ = hZ;
    r.deviationsPdfPath = deviationsPdfPath;
    r.flatnessMapPdfPath = flatnessMapPdfPath;
    r.summaryPngPath = outDir + outBase + "_summary.png";
    return r;
}

//------------------------------------------------------------------------------
// Main program
//------------------------------------------------------------------------------

int main(int argc, char *argv[]) {

// Usage:
//
//   ./flatnessScan [--modules[=geometry.txt]] input.txt [output.root]
//
//------------------------------------------------------------------------------
// 1. Parse command-line arguments, set up the log file, and initialize the
//    ROOT application.
//------------------------------------------------------------------------------
////
// If no output file is specified, defaults to "output.root".
// If the name given does not end with ".root", the extension is added automatically.
//

	// Options (removed from argv before the positional arguments are read):
	//   --modules          also analyze each module region (geometry from
	//                      the default file MODULES_DEFAULT_FILE)
	//   --modules=<file>   same, with another geometry file
	bool doModules = false;
	std::string modulesFile = MODULES_DEFAULT_FILE;
	{
		int k = 1;
		for (int i = 1; i < argc; ++i) {
			std::string a = argv[i];
			if (a == "--modules") { doModules = true; }
			else if (a.rfind("--modules=", 0) == 0) { doModules = true; modulesFile = a.substr(10); }
			else argv[k++] = argv[i];
		}
		argc = k;
		argv[argc] = nullptr;
	}

	if (argc < 2) {
		std::cerr << "Usage: " << argv[0] << " [--modules[=geometry.txt]] input.txt [output.root]" << std::endl;
		return 1;
	}

	std::string filename = argv[1];

	// If the input name has no extension (no '.' after the last path
	// separator), assume ".txt", the CMM export format: "Layer1P02TopScan"
	// is read as "Layer1P02TopScan.txt".
	{
		size_t lastSep = filename.find_last_of("/\\");
		std::string leaf = (lastSep == std::string::npos) ? filename : filename.substr(lastSep + 1);
		if (!leaf.empty() && leaf.find('.') == std::string::npos) {
			filename += ".txt";
			std::cout << "Input has no extension: using " << filename << std::endl;
		}
	}

	// Default output basename tracks the input file: strip any directory
	// path and extension from the input filename. An explicit output name
	// on the command line (argv[2]) still overrides everything below.
	//
	// Every run is collected into its own fresh subfolder named after the
	// input file, created alongside it -- the SEQUENTIAL NUMBER is on the
	// folder, not on the files inside it (e.g. input "myPoints.csv"
	// produces "myPoints_1/myPoints.root" + "myPoints_1/myPoints.log" on
	// the first run, "myPoints_2/myPoints.root" + "myPoints_2/myPoints.log"
	// on the next, and so on).
	std::string inputBase = filename;
	std::string inputDir;  // directory the input file lives in, including trailing slash (may be empty)
	size_t slashPos = inputBase.find_last_of("/\\");
	if (slashPos != std::string::npos) {
		inputDir = inputBase.substr(0, slashPos + 1);
		inputBase = inputBase.substr(slashPos + 1);
	}
	size_t dotPos = inputBase.find_last_of('.');
	if (dotPos != std::string::npos) inputBase = inputBase.substr(0, dotPos);

	// --modules: find the face from the input name and load the module
	// geometry now, so that a problem stops the program before the output
	// folder is created.
	ModuleGeometry geom;
	std::string face;
	if (doModules) {
		std::string lb = toLower(inputBase);
		bool isTop = lb.find("top") != std::string::npos;
		bool isBottom = lb.find("bottom") != std::string::npos;
		if (isTop == isBottom) {
			std::cerr << "Error: --modules needs the input file name to contain either \"Top\" or \"Bottom\" ("
			          << inputBase << ")" << std::endl;
			return 1;
		}
		face = isTop ? "top" : "bottom";
		if (!loadModuleGeometry(modulesFile, geom)) return 1;
		if (!geom.faces.count(face)) {
			std::cerr << "Error: no 'face " << face << "' line in " << modulesFile << std::endl;
			return 1;
		}
		bool any = false;
		for (const auto &m : geom.modules) any = any || (m.face == face);
		if (!any) {
			std::cerr << "Error: no modules for the " << face << " face in " << modulesFile << std::endl;
			return 1;
		}
	}

	// outDir holds the directory all outputs for this run land in (the
	// fresh numbered subfolder in the default case, or whatever directory
	// the explicit output name points at). Used later to place the PDF
	// snapshots of the deviations histogram and the flatness map.
	std::string outname;
	std::string outDir;
	if (argc >= 3) {
		outname = argv[2];
		size_t outSlash = outname.find_last_of("/\\");
		outDir = (outSlash != std::string::npos) ? outname.substr(0, outSlash + 1) : "";
	} else {
		int runN = 1;
		while (true) {
			outDir = inputDir + inputBase + "_" + std::to_string(runN) + "/";
			if (!std::filesystem::exists(outDir)) break;
			++runN;
		}
		std::filesystem::create_directories(outDir);
		outname = outDir + inputBase + ".root";
	}
	// Append ".root" if missing (case-insensitive)
	if (outname.size() < 5 ||
		(outname.substr(outname.size() - 5) != ".root" &&
		 outname.substr(outname.size() - 5) != ".ROOT")) {
		outname += ".root";
	}

	// Derive a matching log file name (same base name, ".log" extension) and
	// mirror everything written to std::cout / std::cerr into it, so every
	// run leaves a complete text record alongside the ROOT output file.
	std::string logname = outname.substr(0, outname.size() - 5) + ".log";
	std::ofstream logFile(logname.c_str());
	if (!logFile) {
		std::cerr << "Warning: could not open log file \"" << logname
		          << "\" -- continuing without a log file." << std::endl;
	}
	TeeBuf teeOutBuf(std::cout.rdbuf(), logFile.rdbuf());
	TeeBuf teeErrBuf(std::cerr.rdbuf(), logFile.rdbuf());
	std::streambuf* origCoutBuf = std::cout.rdbuf(&teeOutBuf);
	std::streambuf* origCerrBuf = std::cerr.rdbuf(&teeErrBuf);

	cout << "\n====================================\n";
	cout << " FlatnessScan " << FLATNESSSCAN_GIT_VERSION << " — Luciano Ristori\n";
	cout << " common:      " << COMMON_GIT_VERSION << "\n";
	cout << " Built: " << __DATE__ << " " << __TIME__ << endl;
	cout << "====================================\n";
	cout << "Log file: " << logname << endl;
	if (doModules)
		cout << "Modules: " << face << " face, geometry from " << modulesFile << endl;

	// Initialize ROOT GUI
	TApplication app("app", &argc, argv);
	gROOT->SetBatch(false); // enable GUI
	TH1::AddDirectory(kTRUE);

    // 2. Read 3D points from input file
    
	cout << "Data file: " << filename << endl;
    int n = 3;
    std::vector<Point> points = readPoints(filename, n);
    if (points.empty()) {
        std::cerr << "No valid points found. Exiting." << std::endl;
        return 1;
    }

    cout << "Read " << points.size() << " valid points." << endl;

    TFile outfile(outname.c_str(), "RECREATE");

    // write code version to histogram file
    TNamed versionTag("FlatnessScanVersion", FLATNESSSCAN_GIT_VERSION);
	versionTag.Write();
    TNamed commonVersionTag("CommonVersion", COMMON_GIT_VERSION);
	commonVersionTag.Write();

    // Steps 3 to 8b for the full scan (interactive canvases as always).
    SurfaceResult full = analyzeSurface(points, outDir, inputBase, "", &outfile);
    std::vector<TH1D*> hists = full.hists;
    TGraph *g2 = full.g2;
    TH2D *hZ = full.hZ;
    std::string deviationsPdfPath = full.deviationsPdfPath;
    std::string flatnessMapPdfPath = full.flatnessMapPdfPath;

    // 8c. --modules: the same analysis for each module region of this face.
    //     The region is the bounding rectangle of the module's 4 mounting
    //     holes, converted from drawing to scan coordinates. Module canvases
    //     are made in batch mode (written to files, not opened on screen);
    //     their ROOT objects go into a subdirectory per module (e.g. "M2").
    std::vector<SurfaceResult> moduleResults;
    if (doModules) {
        const FaceMap &fm = geom.faces.at(face);
        std::vector<ModuleRegion> regions;
        for (const auto &m : geom.modules)
            if (m.face == face) regions.push_back(moduleRegion(m, fm));

        bool wasBatch = gROOT->IsBatch();
        gROOT->SetBatch(true);
        for (const auto &reg : regions) {
            std::vector<Point> sub;
            for (const auto &p : points)
                if (p.coords[0] >= reg.xMin && p.coords[0] <= reg.xMax &&
                    p.coords[1] >= reg.yMin && p.coords[1] <= reg.yMax)
                    sub.push_back(p);
            {
                FloatingPointPrecision fpp(cout, 5);
                cout << "\n====================================\n";
                cout << " Module " << reg.name << " (" << face << " face): "
                     << sub.size() << " points in scan x [" << reg.xMin << ", " << reg.xMax
                     << "], y [" << reg.yMin << ", " << reg.yMax << "] mm\n";
                cout << "====================================\n";
            }
            SurfaceResult mr;
            if (sub.size() < 4) {
                std::cerr << "Warning: module " << reg.name << " has fewer than 4 points -- skipped.\n";
                mr.nPoints = sub.size();
                mr.sigmaUm = mr.flatnessUm = std::numeric_limits<double>::quiet_NaN();
            } else {
                TDirectory *md = outfile.mkdir(reg.name.c_str());
                mr = analyzeSurface(sub, outDir, inputBase + "_" + reg.name, "_" + reg.name, md);
            }
            moduleResults.push_back(mr);
        }
        gROOT->SetBatch(wasBatch);
        outfile.cd();

        // One line per region, full scan first, in "<input>_modules.csv".
        std::string modCsvPath = outDir + inputBase + "_modules.csv";
        std::ofstream modCsv(modCsvPath);
        modCsv << "Region,Face,Points,Xmin_mm,Xmax_mm,Ymin_mm,Ymax_mm,Sigma_um,Flatness_um\n";
        modCsv << std::fixed << std::setprecision(2);
        modCsv << "Full," << face << "," << full.nPoints << ",,,,,"
               << full.sigmaUm << "," << full.flatnessUm << "\n";
        cout << "\n----------------------------------\n";
        cout << "  Module summary (" << face << " face)\n";
        cout << "  Region  Points   sigma [µm]  Flatness [µm]\n";
        {
            std::ios_base::fmtflags oldFlags = cout.flags();
            std::streamsize oldPrec = cout.precision();
            cout << std::fixed << std::setprecision(2);
            cout << "  Full    " << std::setw(6) << full.nPoints << "   " << std::setw(10) << full.sigmaUm
                 << "  " << std::setw(13) << full.flatnessUm << "\n";
            for (size_t i = 0; i < regions.size(); ++i) {
                const auto &reg = regions[i]; const auto &mr = moduleResults[i];
                modCsv << reg.name << "," << face << "," << mr.nPoints << ","
                       << reg.xMin << "," << reg.xMax << "," << reg.yMin << "," << reg.yMax << ","
                       << mr.sigmaUm << "," << mr.flatnessUm << "\n";
                cout << "  " << std::left << std::setw(6) << reg.name << std::right << "  "
                     << std::setw(6) << mr.nPoints << "   " << std::setw(10) << mr.sigmaUm
                     << "  " << std::setw(13) << mr.flatnessUm << "\n";
            }
            cout.flags(oldFlags);
            cout.precision(oldPrec);
        }
        cout << "----------------------------------\n";
        cout << "Module results (CSV) written to " << modCsvPath << endl;
    }

	//------------------------------------------------------------------------------
	// 9. Run ROOT GUI loop
	//------------------------------------------------------------------------------
	//
	// Close the output file before entering the interactive ROOT GUI loop.
	// Canvases remain accessible even after the file is closed.
	//


	std::cout << "\nHistograms written to " << outname << std::endl;
	std::cout << "Log written to " << logname << std::endl;
	if (!deviationsPdfPath.empty())
		std::cout << "Deviations histogram (PDF) written to " << deviationsPdfPath << std::endl;
	if (!flatnessMapPdfPath.empty())
		std::cout << "Flatness map (PDF) written to " << flatnessMapPdfPath << std::endl;
	std::cout << "\nHit ctrl-c to exit" << std:: endl;



	// detach histograms from file so they survive after outfile.Close()
	for (TH1D* hist : hists) {
		hist->SetDirectory(nullptr);
		//hist->Write();
	}
	// detach and write scatter plot
	outfile.cd();
	g2->Write();
	// detach module histograms too
	for (auto &mr : moduleResults) {
		for (TH1D* hist : mr.hists) hist->SetDirectory(nullptr);
		if (mr.hZ) mr.hZ->SetDirectory(nullptr);
	}

	// write flatness map if present
	if (hZ) {
		hZ->SetDirectory(nullptr);
		//hZ->Write();
	}
		outfile.Close();

	// Enter the ROOT GUI event loop — close all canvases or press Ctrl+C to exit.

	app.Run();

	// Restore the original stream buffers (reached only if all canvases are
	// closed normally rather than via Ctrl+C).
	std::cout.rdbuf(origCoutBuf);
	std::cerr.rdbuf(origCerrBuf);

    return 0;
}
