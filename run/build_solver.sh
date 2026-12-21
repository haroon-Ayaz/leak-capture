#!/bin/bash
# Rebuild from the installed OpenCFD v2312 source, preserving upstream notices.
set -eu
mkdir -p work/solver
cd work/solver
src="$FOAM_APP/solvers/lagrangian/DPMFoam"
cp "$src"/*.{C,H} .
cp -r "$src/MPPICFoam" .
ln -sfn "$src/DPMTurbulenceModels" DPMTurbulenceModels
# Solve for kinematic pressure minus g.x. Particle buoyancy still uses g.
sed -i 's/ + rAUcf\*(g \& mesh.Sf())//' UcEqn.H
grep -q 'g & mesh.Sf' UcEqn.H && exit 1
sed -i '/#include "createFields.H"/a\    kinematicCloud.rndGen().reset(Pstream::myProcNo() + runTime.controlDict().getOrDefault<label>("seedOffset", 0));' DPMFoam.C
cp ../../cases/template/filter.H .
sed -i '/#include "createFields.H"/a\    volScalarField rawTheta(IOobject("rawTheta", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE), kinematicCloud.theta());' DPMFoam.C
sed -i '/alphac = max(1.0 - kinematicCloud.theta(), alphacMin);/c\        rawTheta = kinematicCloud.theta();\n        alphac = 1.0 - rawTheta;\n        #include "filter.H"' DPMFoam.C
for ext in C H; do
    sed -e 's/Implicit/FilteredImplicit/g' -e 's/"implicit"/"filteredImplicit"/g' \
        -e 's/alpha_ = max(this->owner().theta(), alphaMin_);/alpha_ = max(1.0 - mesh.lookupObject<volScalarField>("alpha.water"), alphaMin_);/' \
        "$FOAM_SRC/lagrangian/intermediate/lnInclude/Implicit.$ext" > "FilteredImplicit.$ext"
done
cp ../../cases/template/register.C MPPICFoam/
cd MPPICFoam
sed -i '1i register.C' Make/files
sed -i 's|$(FOAM_APPBIN)/MPPICFoam|$(FOAM_USER_APPBIN)/leakMPPICFoam|' Make/files
wmake -j 2
