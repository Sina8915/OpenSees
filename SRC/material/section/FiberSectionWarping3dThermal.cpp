/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** ****************************************************************** */

// Description: FiberSectionWarping3d with temperature-dependent fibres
// (see FiberSectionWarping3dThermal.h).
//
//   section FiberWarpingThermal $tag -GJ $GJ <-constGJ>
//   section FiberWarpingThermal $tag -torsion $matTag <-constGJ>
//       fiber $y $z $A $matTag $omega
//       ...

#include <stdlib.h>
#include <string.h>
#include <math.h>

#include <Channel.h>
#include <Vector.h>
#include <Matrix.h>
#include <MatrixUtil.h>
#include <Fiber.h>
#include <classTags.h>
#include <FiberSectionWarping3dThermal.h>
#include <ID.h>
#include <FEM_ObjectBroker.h>
#include <Information.h>
#include <MaterialResponse.h>
#include <UniaxialMaterial.h>
#include <ElasticMaterial.h>
#include <elementAPI.h>

ID FiberSectionWarping3dThermal::code(6);

void* OPS_FiberSectionWarping3dThermal()
{
  if (OPS_GetNumRemainingInputArgs() < 1) {
    opserr << "insufficient arguments for FiberWarpingThermal\n";
    return 0;
  }
  int numData = 1;
  int tag;
  if (OPS_GetIntInput(&numData, &tag) < 0) {
    opserr << "FiberWarpingThermal - unable to read tag" << endln;
    return 0;
  }

  UniaxialMaterial *torsion = 0;
  bool deleteTorsion = false;
  bool scaleGJ = true;
  while (OPS_GetNumRemainingInputArgs() > 0) {
    const char *opt = OPS_GetString();
    if (strcmp(opt, "-GJ") == 0 && OPS_GetNumRemainingInputArgs() > 0) {
      double GJ;
      if (OPS_GetDoubleInput(&numData, &GJ) < 0) {
        opserr << "WARNING FiberWarpingThermal: failed to read GJ\n";
        return 0;
      }
      if (deleteTorsion && torsion != 0) delete torsion;
      torsion = new ElasticMaterial(0, GJ);
      deleteTorsion = true;
    } else if (strcmp(opt, "-torsion") == 0 && OPS_GetNumRemainingInputArgs() > 0) {
      int torsionTag;
      if (OPS_GetIntInput(&numData, &torsionTag) < 0) {
        opserr << "WARNING FiberWarpingThermal: failed to read torsion tag\n";
        return 0;
      }
      torsion = OPS_getUniaxialMaterial(torsionTag);
      if (torsion == 0) {
        opserr << "WARNING FiberWarpingThermal: torsion material " << torsionTag << " not found\n";
        return 0;
      }
    } else if (strcmp(opt, "-constGJ") == 0) {
      scaleGJ = false;
    } else if (strcmp(opt, "-noCentroid") == 0) {
      // fibre coordinates are always taken as given (about the shear centre)
    } else {
      opserr << "WARNING FiberWarpingThermal: unknown option " << opt << endln;
    }
  }
  if (torsion == 0) {
    opserr << "WARNING FiberWarpingThermal " << tag << ": torsion not specified (-GJ $GJ or -torsion $matTag)\n";
    return 0;
  }
  SectionForceDeformation *section = new FiberSectionWarping3dThermal(tag, *torsion, scaleGJ);
  if (deleteTorsion)
    delete torsion;
  return section;
}

FiberSectionWarping3dThermal::FiberSectionWarping3dThermal(int tag, UniaxialMaterial &torsion, bool scale):
  SectionForceDeformation(tag, SEC_TAG_FiberSectionWarping3dThermal),
  numFibers(0), theMaterials(0), matData(0), fiberT(0), fiberTMax(0), fiberEref(0), fiberEps(0),
  e(8), eCommit(8), s(0), ks(0), theTorsion(0), scaleGJ(scale), kGJ(1.0),
  sT(6), averageThermalElong(6)
{
  theTorsion = torsion.getCopy();
  if (theTorsion == 0)
    opserr << "FiberSectionWarping3dThermal -- failed to get copy of torsion material\n";
  s = new Vector(sData, 6);
  ks = new Matrix(kData, 6, 6);
  for (int i = 0; i < 6; i++) sData[i] = 0.0;
  for (int i = 0; i < 36; i++) kData[i] = 0.0;
  code(0) = SECTION_RESPONSE_P;
  code(1) = SECTION_RESPONSE_MZ;
  code(2) = SECTION_RESPONSE_MY;
  code(3) = SECTION_RESPONSE_W;
  code(4) = SECTION_RESPONSE_B;
  code(5) = SECTION_RESPONSE_T;
}

FiberSectionWarping3dThermal::FiberSectionWarping3dThermal():
  SectionForceDeformation(0, SEC_TAG_FiberSectionWarping3dThermal),
  numFibers(0), theMaterials(0), matData(0), fiberT(0), fiberTMax(0), fiberEref(0), fiberEps(0),
  e(8), eCommit(8), s(0), ks(0), theTorsion(0), scaleGJ(true), kGJ(1.0),
  sT(6), averageThermalElong(6)
{
  s = new Vector(sData, 6);
  ks = new Matrix(kData, 6, 6);
  for (int i = 0; i < 6; i++) sData[i] = 0.0;
  for (int i = 0; i < 36; i++) kData[i] = 0.0;
  code(0) = SECTION_RESPONSE_P;
  code(1) = SECTION_RESPONSE_MZ;
  code(2) = SECTION_RESPONSE_MY;
  code(3) = SECTION_RESPONSE_W;
  code(4) = SECTION_RESPONSE_B;
  code(5) = SECTION_RESPONSE_T;
}

FiberSectionWarping3dThermal::~FiberSectionWarping3dThermal()
{
  if (theMaterials != 0) {
    for (int i = 0; i < numFibers; i++)
      if (theMaterials[i] != 0) delete theMaterials[i];
    delete [] theMaterials;
  }
  if (matData != 0) delete [] matData;
  if (fiberT != 0) delete [] fiberT;
  if (fiberTMax != 0) delete [] fiberTMax;
  if (fiberEref != 0) delete [] fiberEref;
  if (fiberEps != 0) delete [] fiberEps;
  if (s != 0) delete s;
  if (ks != 0) delete ks;
  if (theTorsion != 0) delete theTorsion;
}

int
FiberSectionWarping3dThermal::addFiber(Fiber &newFiber)
{
  int n = numFibers + 1;
  UniaxialMaterial **newMats = new UniaxialMaterial *[n];
  double *newData = new double[4*n];
  double *newT = new double[n];
  double *newTMax = new double[n];
  double *newEref = new double[n];
  double *newEps = new double[n];
  for (int i = 0; i < numFibers; i++) {
    newMats[i] = theMaterials[i];
    for (int k = 0; k < 4; k++) newData[4*i+k] = matData[4*i+k];
    newT[i] = fiberT[i];
    newTMax[i] = fiberTMax[i];
    newEref[i] = fiberEref[i];
    newEps[i] = fiberEps[i];
  }
  double yLoc, zLoc;
  newFiber.getFiberLocation(yLoc, zLoc);
  newData[4*numFibers]   = -yLoc;               // as FiberSectionWarping3d
  newData[4*numFibers+1] = zLoc;
  newData[4*numFibers+2] = newFiber.getArea();
  newData[4*numFibers+3] = newFiber.getSectorial();
  newT[numFibers] = 0.0;
  newTMax[numFibers] = 0.0;
  newEref[numFibers] = -1.0;                    // not yet known
  newEps[numFibers] = 0.0;
  newMats[numFibers] = newFiber.getMaterial()->getCopy();
  if (newMats[numFibers] == 0) {
    opserr << "FiberSectionWarping3dThermal::addFiber -- failed to get copy of a Material\n";
    delete [] newMats; delete [] newData; delete [] newT; delete [] newTMax; delete [] newEref; delete [] newEps;
    return -1;
  }
  if (theMaterials != 0) delete [] theMaterials;
  if (matData != 0) delete [] matData;
  if (fiberT != 0) delete [] fiberT;
  if (fiberTMax != 0) delete [] fiberTMax;
  if (fiberEref != 0) delete [] fiberEref;
  if (fiberEps != 0) delete [] fiberEps;
  theMaterials = newMats; matData = newData; fiberT = newT; fiberTMax = newTMax;
  fiberEref = newEref; fiberEps = newEps;
  numFibers = n;
  return 0;
}

// thermal elongation and E of fibre i at temperature T (0 if the material has no thermal law)
static void elongTangent(UniaxialMaterial *mat, double T, double TMax, double &E, double &elong)
{
  static Vector tData(4);
  static Information iData(tData);
  tData(0) = T;
  tData(1) = 0.0;
  tData(2) = 0.0;
  tData(3) = TMax;
  iData.setVector(tData);
  if (mat->getVariable("ElongTangent", iData) != 0) {
    E = 0.0;
    elong = 0.0;
    return;
  }
  tData = iData.getData();
  E = tData(1);
  elong = tData(2);
}

int
FiberSectionWarping3dThermal::setTrialSectionDeformation(const Vector &deforms)
{
  int res = 0;
  e = deforms;
  for (int i = 0; i < 36; i++) kData[i] = 0.0;
  for (int i = 0; i < 6; i++) sData[i] = 0.0;

  double d0 = deforms(0), d1 = deforms(1), d2 = deforms(2), d3 = deforms(3);
  double d4 = deforms(4), d5 = deforms(5), d6 = deforms(6), d7 = deforms(7);

  for (int i = 0; i < numFibers; i++) {
    UniaxialMaterial *theMat = theMaterials[i];
    double y = matData[4*i];
    double z = matData[4*i+1];
    double A = matData[4*i+2];
    double omig = matData[4*i+3];
    double r2 = y*y + z*z;

    // total strain (FiberSectionWarping3d, with the second-order terms). The tangent below is
    // d(s)/d(e) with s = [int(sig), -int(sig y), -int(sig z), int(sig r2), -int(sig omega), T]: the
    // omega couplings are -omega, +y omega, +z omega, -r2 omega (FiberSectionWarping3d has the opposite
    // signs; they vanish for a symmetric elastic section but not once the fibres yield unevenly)
    double strain = d0 - y*d1 - z*d2 - omig*d3 + 0.5*d5*d5 + 0.5*d6*d6 + 0.5*r2*d4*d4 - y*d7*d2 + z*d7*d1;
    fiberEps[i] = strain;

    double ET = 0.0, elong = 0.0, stress = 0.0, tangent = 0.0;
    double T = fiberT[i];
    elongTangent(theMat, T, fiberTMax[i], ET, elong);
    // mechanical strain = total strain - free thermal strain
    res += theMat->setTrial(strain - elong, T, stress, tangent, elong);

    double value = tangent * A;
    kData[0]  += value;
    kData[1]  += -y*value;
    kData[2]  += -z*value;
    kData[3]  += r2*value;
    kData[4]  += -omig*value;
    kData[7]  += y*y*value;
    kData[8]  += y*z*value;
    kData[9]  += -y*r2*value;
    kData[10] += y*omig*value;
    kData[14] += z*z*value;
    kData[15] += -z*r2*value;
    kData[16] += z*omig*value;
    kData[21] += r2*r2*value;
    kData[22] += -omig*r2*value;
    kData[28] += omig*omig*value;

    double fs0 = stress * A;
    sData[0] += fs0;
    sData[1] += -fs0*y;
    sData[2] += -fs0*z;
    sData[3] += fs0*r2;
    sData[4] += -fs0*omig;
  }
  kData[6] = kData[1];  kData[12] = kData[2]; kData[18] = kData[3]; kData[24] = kData[4];
  kData[13] = kData[8]; kData[19] = kData[9]; kData[25] = kData[10];
  kData[20] = kData[15]; kData[26] = kData[16];
  kData[27] = kData[22];

  if (theTorsion != 0) {
    double stress, tangent;
    res += theTorsion->setTrial(d4, stress, tangent);
    sData[5] = kGJ*stress;
    kData[35] = kGJ*tangent;
  }
  return res;
}

void
FiberSectionWarping3dThermal::sumFibres(bool initial)
{
  for (int i = 0; i < 36; i++) kData[i] = 0.0;
  for (int i = 0; i < 6; i++) sData[i] = 0.0;
  for (int i = 0; i < numFibers; i++) {
    UniaxialMaterial *theMat = theMaterials[i];
    double y = matData[4*i], z = matData[4*i+1], A = matData[4*i+2], omig = matData[4*i+3];
    double r2 = y*y + z*z;
    double value = A * (initial ? theMat->getInitialTangent() : theMat->getTangent());
    kData[0]  += value;
    kData[1]  += -y*value;
    kData[2]  += -z*value;
    kData[3]  += r2*value;
    kData[4]  += -omig*value;
    kData[7]  += y*y*value;
    kData[8]  += y*z*value;
    kData[9]  += -y*r2*value;
    kData[10] += y*omig*value;
    kData[14] += z*z*value;
    kData[15] += -z*r2*value;
    kData[16] += z*omig*value;
    kData[21] += r2*r2*value;
    kData[22] += -omig*r2*value;
    kData[28] += omig*omig*value;
    if (!initial) {
      double fs0 = theMat->getStress() * A;
      sData[0] += fs0;
      sData[1] += -fs0*y;
      sData[2] += -fs0*z;
      sData[3] += fs0*r2;
      sData[4] += -fs0*omig;
    }
  }
  kData[6] = kData[1];  kData[12] = kData[2]; kData[18] = kData[3]; kData[24] = kData[4];
  kData[13] = kData[8]; kData[19] = kData[9]; kData[25] = kData[10];
  kData[20] = kData[15]; kData[26] = kData[16];
  kData[27] = kData[22];
  if (theTorsion != 0) {
    kData[35] = kGJ*(initial ? theTorsion->getInitialTangent() : theTorsion->getTangent());
    if (!initial)
      sData[5] = kGJ*theTorsion->getStress();
  }
}

const Matrix&
FiberSectionWarping3dThermal::getInitialTangent(void)
{
  static double kInit[36];
  static Matrix kInitial(kInit, 6, 6);
  double kSave[36], sSave[6];
  for (int i = 0; i < 36; i++) kSave[i] = kData[i];
  for (int i = 0; i < 6; i++) sSave[i] = sData[i];
  this->sumFibres(true);
  for (int i = 0; i < 36; i++) { kInit[i] = kData[i]; kData[i] = kSave[i]; }
  for (int i = 0; i < 6; i++) sData[i] = sSave[i];
  return kInitial;
}

const Vector&
FiberSectionWarping3dThermal::getSectionDeformation(void)
{
  return e;
}

const Matrix&
FiberSectionWarping3dThermal::getSectionTangent(void)
{
  return *ks;
}

const Vector&
FiberSectionWarping3dThermal::getStressResultant(void)
{
  return *s;
}


// ---- per-fibre temperatures (eleLoad -beamThermal -fiber T1 ... TN) --------------------------------
// The thermal data is [marker, N, T1 ... TN] (Beam3dThermalAction, indicator 7): fibre i takes T(i+1),
// in the section's fibre order (see the "fiberLocs" response). Returns 1 for per-fibre data, 0 for the
// other -beamThermal forms, -1 (with a warning) when N is not the number of fibres: no temperature is set.
static int
perFiberThermalData(const Vector &d, int numFibers, int secTag)
{
  if (d.Size() < 2 || d(0) != -987654.0)
    return 0;
  if ((int)d(1) != numFibers || d.Size() != numFibers + 2) {
    static int numWarnings = 0;
    if (numWarnings++ < 10)
      opserr << "WARNING FiberSectionWarping3dThermal " << secTag << ": -beamThermal -fiber gives " << (int)d(1)
             << " temperatures for " << numFibers << " fibres; no temperature is applied\n";
    return -1;
  }
  return 1;
}

// Sets the fibre temperatures from the -beamThermal data (same data and the same
// fibre-location convention as FiberSection3dThermal) and returns the restrained
// thermal resultants sum(E A eps_th), sum(-E A eps_th y), sum(-E A eps_th z) (for information).
const Vector&
FiberSectionWarping3dThermal::getTemperatureStress(const Vector &dataMixed)
{
  sT.Zero();
  averageThermalElong.Zero();
  int perFiber = perFiberThermalData(dataMixed, numFibers, this->getTag());
  double sumEA = 0.0, sumEA0 = 0.0, sumA = 0.0, sumElongA = 0.0;
  for (int i = 0; i < numFibers; i++) {
    UniaxialMaterial *theMat = theMaterials[i];
    double y = matData[4*i];              // = -(fibre y as input)
    double z = matData[4*i+1];
    double A = matData[4*i+2];
    double E, elong;
    if (fiberEref[i] < 0.0) {             // E at 20 C, once
      elongTangent(theMat, 20.0, 20.0, E, elong);
      fiberEref[i] = E;
    }
    double T = (perFiber != 0) ? ((perFiber > 0) ? dataMixed(i + 2) : 0.0)   // per-fibre temperatures
                               : this->determineFiberTemperature(dataMixed, y, z);
    if (T > fiberTMax[i]) fiberTMax[i] = T;
    fiberT[i] = T;
    elongTangent(theMat, T, fiberTMax[i], E, elong);
    double F = E*A*elong;
    sT(0) += F;
    sT(1) += -F*y;
    sT(2) += -F*z;
    sumEA += E*A;
    sumEA0 += fiberEref[i]*A;
    sumA += A;
    sumElongA += elong*A;
  }
  if (sumA > 0.0) averageThermalElong(0) = sumElongA/sumA;
  if (scaleGJ && sumEA0 > 0.0 && sumEA > 0.0)
    kGJ = sumEA/sumEA0;
  else
    kGJ = 1.0;
  return sT;
}

const Vector&
FiberSectionWarping3dThermal::getThermalElong(void)
{
  return averageThermalElong;
}

int
FiberSectionWarping3dThermal::commitState(void)
{
  int err = 0;
  for (int i = 0; i < numFibers; i++)
    err += theMaterials[i]->commitState();
  if (theTorsion != 0)
    err += theTorsion->commitState();
  eCommit = e;
  return err;
}

int
FiberSectionWarping3dThermal::revertToLastCommit(void)
{
  int err = 0;
  e = eCommit;
  for (int i = 0; i < numFibers; i++)
    err += theMaterials[i]->revertToLastCommit();
  if (theTorsion != 0)
    err += theTorsion->revertToLastCommit();
  this->sumFibres(false);
  return err;
}

int
FiberSectionWarping3dThermal::revertToStart(void)
{
  int err = 0;
  e.Zero();
  eCommit.Zero();
  for (int i = 0; i < numFibers; i++) {
    err += theMaterials[i]->revertToStart();
    fiberT[i] = 0.0;
    fiberTMax[i] = 0.0;
    fiberEps[i] = 0.0;
  }
  if (theTorsion != 0)
    err += theTorsion->revertToStart();
  kGJ = 1.0;
  this->sumFibres(false);
  return err;
}

SectionForceDeformation*
FiberSectionWarping3dThermal::getCopy(void)
{
  FiberSectionWarping3dThermal *theCopy = new FiberSectionWarping3dThermal();
  theCopy->setTag(this->getTag());
  theCopy->numFibers = numFibers;
  if (numFibers > 0) {
    theCopy->theMaterials = new UniaxialMaterial *[numFibers];
    theCopy->matData = new double[4*numFibers];
    theCopy->fiberT = new double[numFibers];
    theCopy->fiberTMax = new double[numFibers];
    theCopy->fiberEref = new double[numFibers];
    theCopy->fiberEps = new double[numFibers];
    for (int i = 0; i < numFibers; i++) {
      for (int k = 0; k < 4; k++) theCopy->matData[4*i+k] = matData[4*i+k];
      theCopy->fiberT[i] = fiberT[i];
      theCopy->fiberTMax[i] = fiberTMax[i];
      theCopy->fiberEref[i] = fiberEref[i];
      theCopy->fiberEps[i] = fiberEps[i];
      theCopy->theMaterials[i] = theMaterials[i]->getCopy();
      if (theCopy->theMaterials[i] == 0) {
        opserr << "FiberSectionWarping3dThermal::getCopy -- failed to get copy of a Material\n";
        exit(-1);
      }
    }
  }
  theCopy->e = e;
  theCopy->eCommit = eCommit;
  for (int i = 0; i < 36; i++) theCopy->kData[i] = kData[i];
  for (int i = 0; i < 6; i++) theCopy->sData[i] = sData[i];
  theCopy->theTorsion = (theTorsion != 0) ? theTorsion->getCopy() : 0;
  theCopy->scaleGJ = scaleGJ;
  theCopy->kGJ = kGJ;
  return theCopy;
}

const ID&
FiberSectionWarping3dThermal::getType()
{
  return code;
}

int
FiberSectionWarping3dThermal::getOrder() const
{
  return 6;
}

int
FiberSectionWarping3dThermal::sendSelf(int commitTag, Channel &theChannel)
{
  opserr << "FiberSectionWarping3dThermal::sendSelf - not implemented\n";
  return -1;
}

int
FiberSectionWarping3dThermal::recvSelf(int commitTag, Channel &theChannel, FEM_ObjectBroker &theBroker)
{
  opserr << "FiberSectionWarping3dThermal::recvSelf - not implemented\n";
  return -1;
}

void
FiberSectionWarping3dThermal::Print(OPS_Stream &s, int flag)
{
  s << "\nFiberSectionWarping3dThermal, tag: " << this->getTag() << endln;
  s << "\tNumber of Fibers: " << numFibers << endln;
  s << "\tGJ factor (temperature): " << kGJ << (scaleGJ ? "" : " (constant GJ)") << endln;
  if (flag == 1) {
    for (int i = 0; i < numFibers; i++) {
      s << "\nLocation (y, z) = (" << -matData[4*i] << ", " << matData[4*i+1] << ")";
      s << "\nArea = " << matData[4*i+2] << ", omega = " << matData[4*i+3] << ", T = " << fiberT[i] << endln;
      theMaterials[i]->Print(s, flag);
    }
  }
}

Response*
FiberSectionWarping3dThermal::setResponse(const char **argv, int argc, OPS_Stream &output)
{
  if (argc > 2 && (strcmp(argv[0], "fiber") == 0 || strcmp(argv[0], "-fiber") == 0)) {
    int key = -1;
    int passarg;
    if (argc <= 3) {                       // fiber $num $response
      key = atoi(argv[1]);
      passarg = 2;
    } else {                               // fiber $y $z <$matTag> $response
      double yCoord = atof(argv[1]);
      double zCoord = atof(argv[2]);
      int matTag = -1;
      passarg = 3;
      if (argc > 4) {
        char *end = 0;
        long v = strtol(argv[3], &end, 10);
        if (end != argv[3] && *end == '\0') {
          matTag = (int)v;
          passarg = 4;
        }
      }
      double best = 0.0;
      for (int j = 0; j < numFibers; j++) {
        if (matTag >= 0 && theMaterials[j]->getTag() != matTag) continue;
        double dy = -matData[4*j] - yCoord, dz = matData[4*j+1] - zCoord;
        double d = dy*dy + dz*dz;
        if (key < 0 || d < best) { best = d; key = j; }
      }
    }
    if (key >= 0 && key < numFibers) {
      output.tag("FiberOutput");
      output.attr("yLoc", -matData[4*key]);
      output.attr("zLoc", matData[4*key+1]);
      output.attr("area", matData[4*key+2]);
      Response *r = theMaterials[key]->setResponse(&argv[passarg], argc-passarg, output);
      output.endTag();
      return r;
    }
    return 0;
  }
  if (argc > 0 && strcmp(argv[0], "fiberLocs") == 0) {
    // y (as used by -beamThermal), z and area of every fibre, in fibre order (for -beamThermal -fiber)
    Vector L(numFibers > 0 ? 3 * numFibers : 1);
    return new MaterialResponse(this, 22, L);
  }
  if (argc > 0 && (strcmp(argv[0], "temperature") == 0 || strcmp(argv[0], "fiberTemps") == 0)) {
    Vector T(numFibers > 0 ? numFibers : 1);
    return new MaterialResponse(this, 20, T);
  }
  if (argc > 0 && strcmp(argv[0], "kGJ") == 0)
    return new MaterialResponse(this, 21, 0.0);
  return SectionForceDeformation::setResponse(argv, argc, output);
}

int
FiberSectionWarping3dThermal::getResponse(int responseID, Information &sectInfo)
{
  if (responseID == 20) {
    Vector T(numFibers > 0 ? numFibers : 1);
    for (int i = 0; i < numFibers; i++) T(i) = fiberT[i];
    return sectInfo.setVector(T);
  }
  if (responseID == 21)
    return sectInfo.setDouble(kGJ);
  if (responseID == 22) {
    Vector L(numFibers > 0 ? 3 * numFibers : 1);
    for (int i = 0; i < numFibers; i++) {
      L(3*i)   = matData[4*i];         // the y of determineFiberTemperature
      L(3*i+1) = matData[4*i+1];
      L(3*i+2) = matData[4*i+2];
    }
    return sectInfo.setVector(L);
  }
  return SectionForceDeformation::getResponse(responseID, sectInfo);
}

// identical to FiberSection3dThermal::determineFiberTemperature
double
FiberSectionWarping3dThermal::determineFiberTemperature(const Vector &DataMixed, double fiberLocy, double fiberLocz)
{
  double FiberTemperature = 0;
  if (DataMixed.Size() == 18) {
    if (fabs(DataMixed(1)) <= 1e-10 && fabs(DataMixed(17)) <= 1e-10)
      return 0;
    double d[18];
    for (int i = 0; i < 18; i++) d[i] = DataMixed(i);
    if (fiberLocy <= d[1])
      opserr << "FiberSectionWarping3dThermal -- fiber loc " << fiberLocy << " is out of the section\n";
    else {
      bool found = false;
      for (int k = 1; k <= 15; k += 2) {
        if (fiberLocy <= d[k+2]) {
          FiberTemperature = d[k-1] - (d[k] - fiberLocy)*(d[k-1] - d[k+1])/(d[k] - d[k+2]);
          found = true;
          break;
        }
      }
      if (!found)
        opserr << "FiberSectionWarping3dThermal -- fiber loc " << fiberLocy << " is out of the section\n";
    }
  }
  else if (DataMixed.Size() == 25) {
    double d[25];
    for (int i = 0; i < 25; i++) d[i] = DataMixed(i);
    if (fabs(d[0]) <= 1e-10 && fabs(d[2]) <= 1e-10 && fabs(d[10]) <= 1e-10 && fabs(d[11]) <= 1e-10)
      return 0;
    if (fiberLocy <= d[1] || fiberLocy > d[9]) {
      // bottom (d[10],d[13],...) or top (d[11],d[14],...) flange, interpolated along z
      int c = (fiberLocy <= d[1]) ? 10 : 11;
      bool found = false;
      for (int k = 12; k <= 21; k += 3) {
        if (fiberLocz <= d[k] && k == 12) break;
        if (fiberLocz <= d[k+3]) {
          int t0 = c + (k-12), t1 = c + (k-12) + 3;
          FiberTemperature = d[t0] - (d[t0] - d[t1])*(d[k] - fiberLocz)/(d[k] - d[k+3]);
          found = true;
          break;
        }
      }
      if (!found)
        opserr << "WARNING: FiberSectionWarping3dThermal failed to find the fiber with locy: " << fiberLocy << " , locZ: " << fiberLocz << endln;
    }
    else {
      for (int k = 1; k <= 7; k += 2) {
        if (fiberLocy <= d[k+2]) {
          FiberTemperature = d[k-1] - (d[k] - fiberLocy)*(d[k-1] - d[k+1])/(d[k] - d[k+2]);
          break;
        }
      }
    }
  }
  else if (DataMixed.Size() == 35) {
    double py[5], pz[5], t[5][5];
    for (int i = 0; i < 5; i++) { py[i] = DataMixed(i); pz[i] = DataMixed(5+i); }
    for (int i = 0; i < 5; i++)
      for (int j = 0; j < 5; j++)
        t[i][j] = DataMixed(10 + 5*i + j);
    if (fabs(t[0][0]) <= 1e-10 && fabs(t[4][4]) <= 1e-10 && fabs(t[4][0]) <= 1e-10 && fabs(t[0][4]) <= 1e-10)
      return 0;
    if (fiberLocy < py[0] || fiberLocz < pz[0]) return t[0][0];
    if (fiberLocy > py[4] || fiberLocz > pz[4]) return t[4][4];
    for (int i = 1; i < 5; i++)
      for (int j = 1; j < 5; j++)
        if (fiberLocy >= py[i-1] && fiberLocy <= py[i] && fiberLocz >= pz[j-1] && fiberLocz <= pz[j]) {
          double sy[4] = {py[i-1], py[i-1], py[i], py[i]};
          double sz[4] = {pz[j-1], pz[j], pz[j], pz[j-1]};
          double sTe[4] = {t[i-1][j-1], t[i-1][j], t[i][j], t[i][j-1]};
          double dsum = 0, Tdsum = 0;
          for (int k = 0; k < 4; k++) {
            double dk = sqrt(pow(fiberLocy - sy[k], 2) + pow(fiberLocz - sz[k], 2));
            if (dk == 0) dk = 1.e-6;
            dsum += 1.0/dk; Tdsum += sTe[k]/dk;
          }
          return dsum == 0 ? 0 : Tdsum/dsum;
        }
  }
  return FiberTemperature;
}
