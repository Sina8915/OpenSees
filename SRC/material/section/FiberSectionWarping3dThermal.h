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

// Description: fibre section with warping (7th DOF) and temperature-
// dependent fibres, for DispBeamColumnWarping3dThermal.
//
// It is FiberSectionWarping3d (sectorial coordinate omega per fibre,
// section deformations [eps0, kz, ky, phi'', phi', v', w', phi] and
// stress resultants [P, Mz, My, Wagner, bimoment, T]) with the thermal
// treatment of FiberSection3dThermal: the fibre temperatures are set by
// getTemperatureStress() (called by the element for every
// -beamThermal load), the thermal strain of each fibre is removed from
// its total strain and the material is called with its temperature.
//
// Torsion: the St Venant stiffness of the torsion material (-GJ or
// -torsion) is scaled by kE = sum(A_i E_i(T_i)) / sum(A_i E_i(20 C)),
// unless -constGJ is given.

#ifndef FiberSectionWarping3dThermal_h
#define FiberSectionWarping3dThermal_h

#include <SectionForceDeformation.h>
#include <Vector.h>
#include <Matrix.h>

class UniaxialMaterial;
class Fiber;
class Response;

class FiberSectionWarping3dThermal : public SectionForceDeformation
{
  public:
    FiberSectionWarping3dThermal();
    FiberSectionWarping3dThermal(int tag, UniaxialMaterial &torsion, bool scaleGJ = true);
    ~FiberSectionWarping3dThermal();

    const char *getClassType(void) const {return "FiberSectionWarping3dThermal";};

    int   setTrialSectionDeformation(const Vector &deforms);
    const Vector &getSectionDeformation(void);

    const Vector &getStressResultant(void);
    const Matrix &getSectionTangent(void);
    const Matrix &getInitialTangent(void);

    // thermal interface (same as FiberSection3dThermal)
    const Vector &getTemperatureStress(const Vector &dataMixed);
    const Vector &getThermalElong(void);
    double determineFiberTemperature(const Vector &dataMixed, double fiberLocy, double fiberLocz);

    int   commitState(void);
    int   revertToLastCommit(void);
    int   revertToStart(void);

    SectionForceDeformation *getCopy(void);
    const ID &getType (void);
    int getOrder (void) const;

    int sendSelf(int cTag, Channel &theChannel);
    int recvSelf(int cTag, Channel &theChannel, FEM_ObjectBroker &theBroker);
    void Print(OPS_Stream &s, int flag = 0);

    Response *setResponse(const char **argv, int argc, OPS_Stream &s);
    int getResponse(int responseID, Information &info);

    int addFiber(Fiber &theFiber);

  private:
    void sumFibres(bool fromMaterials);   // kData, sData from the materials' current state

    int numFibers;
    UniaxialMaterial **theMaterials;
    double *matData;          // per fibre: -y, z, A, omega (as FiberSectionWarping3d)
    double *fiberT;           // fibre temperatures
    double *fiberTMax;        // maximum fibre temperatures
    double *fiberEref;        // E of each fibre at 20 C (for the GJ scaling)
    double *fiberEps;         // last total (mechanical + thermal) fibre strain, for output
    double kData[36];
    double sData[6];

    static ID code;

    Vector e, eCommit;
    Vector *s;
    Matrix *ks;

    UniaxialMaterial *theTorsion;
    bool scaleGJ;
    double kGJ;               // current GJ factor

    Vector sT;                // restrained thermal resultants (for information only)
    Vector averageThermalElong;
};

#endif
