// step2stl: STEP -> binary STL with OpenCASCADE (no Python bindings needed).
//
//   step2stl model.step model.stl [deflection [angular [solids]]]
//
// solids      write every solid to its own file model_000.stl, model_001.stl, ... (one body each in pyCADsas)
//
// deflection  tessellation tolerance relative to the bounding-box diagonal (default 1e-3)
// angular     largest angle between neighbouring facets in rad (default 0.1)
// Coordinates are written as OpenCASCADE hands them out (millimetres for STEP files).
// Build in the MSYS2 UCRT64 shell:  sh build_step2stl.sh      (needs mingw-w64-ucrt-x86_64-opencascade and gcc)

#define _USE_MATH_DEFINES
#include <cmath>
#include <cstdlib>
#include <iostream>

#include <BRepBndLib.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <Bnd_Box.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <STEPControl_Reader.hxx>
#include <StlAPI_Writer.hxx>
#include <TopExp_Explorer.hxx>
#include <BRep_Builder.hxx>
#include <TopoDS_Compound.hxx>
#include <TopAbs_ShapeEnum.hxx>
#include <TopoDS_Shape.hxx>
#include <cstdio>
#include <string>
#include <vector>

int main(int argc, char** argv) {
  if (argc < 3) {
    std::cerr << "usage: step2stl model.step model.stl [deflection [angular]]\n";
    return 2;
  }
  const double deflection = argc > 3 ? std::atof(argv[3]) : 1e-3;
  const double angular = argc > 4 ? std::atof(argv[4]) : 0.1;

  STEPControl_Reader reader;
  if (reader.ReadFile(argv[1]) != IFSelect_RetDone) {
    std::cerr << "step2stl: cannot read STEP file " << argv[1] << "\n";
    return 1;
  }
  reader.TransferRoots();
  TopoDS_Shape shape = reader.OneShape();
  if (shape.IsNull()) {
    std::cerr << "step2stl: STEP file contains no shape\n";
    return 1;
  }
  Bnd_Box box;
  BRepBndLib::Add(shape, box);
  double x0, y0, z0, x1, y1, z1;
  box.Get(x0, y0, z0, x1, y1, z1);
  const double diag = std::sqrt((x1 - x0) * (x1 - x0) + (y1 - y0) * (y1 - y0) + (z1 - z0) * (z1 - z0));

  BRepMesh_IncrementalMesh mesh(shape, deflection * diag, Standard_False, angular, Standard_True);

  StlAPI_Writer writer;
  writer.ASCIIMode() = Standard_False;
  if (argc > 5 && std::string(argv[5]) == "solids") {
    std::string stem(argv[2]);
    if (stem.size() > 4 && stem.substr(stem.size() - 4) == ".stl") stem = stem.substr(0, stem.size() - 4);
    int n = 0;
    for (TopExp_Explorer ex(shape, TopAbs_SOLID); ex.More(); ex.Next(), ++n) {
      char num[16];
      std::snprintf(num, sizeof num, "_%03d.stl", n);
      const std::string out = stem + num;
      if (!writer.Write(ex.Current(), out.c_str())) {
        std::cerr << "step2stl: cannot write " << out << "\n";
        return 1;
      }
    }
    // shells that belong to no solid and faces that belong to no shell (parts modelled as surfaces: screws, nuts ...)
    BRep_Builder builder;
    TopoDS_Compound loose;
    builder.MakeCompound(loose);
    int nloose = 0;
    for (TopExp_Explorer ex(shape, TopAbs_SHELL, TopAbs_SOLID); ex.More(); ex.Next(), ++nloose)
      builder.Add(loose, ex.Current());
    for (TopExp_Explorer ex(shape, TopAbs_FACE, TopAbs_SHELL); ex.More(); ex.Next(), ++nloose)
      builder.Add(loose, ex.Current());
    if (nloose > 0) {
      char num[16];
      std::snprintf(num, sizeof num, "_%03d.stl", n);
      const std::string out = stem + num;
      if (!writer.Write(loose, out.c_str())) {
        std::cerr << "step2stl: cannot write " << out << "\n";
        return 1;
      }
      ++n;
    }
    if (n > 0) return 0;               // no solids and no surfaces: the whole shape below
  }
  if (!writer.Write(shape, argv[2])) {
    std::cerr << "step2stl: cannot write " << argv[2] << "\n";
    return 1;
  }
  return 0;
}
