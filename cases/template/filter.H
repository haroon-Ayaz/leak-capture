// Conservative source redistribution in the locally refined region.
// Integrate by bin across MPI ranks, then apportion by finite-volume cell size.
const scalar width = runTime.controlDict().getOrDefault<scalar>("filterWidth", 0);
if (width > 0)
{
    const scalar centreZ = runTime.controlDict().getOrDefault<scalar>("filterZ",0.05);
    const label n = 9;
    const label count = n*n*n;
    scalarField vol(count, Zero), solid(count, Zero), coeff(count, Zero);
    vectorField impulse(count, Zero);
    auto& Ut = kinematicCloud.UTrans();
    auto& K = kinematicCloud.UCoeff();
    auto& alpha = alphac.primitiveFieldRef();
    auto bin = [&](const point& c)
    {
        const label i = floor(c.x()/width + 4.5);
        const label j = floor(c.y()/width + 4.5);
        const label k = floor((c.z()-centreZ)/width + 4);
        if (min(i,min(j,k)) < 0 || max(i,max(j,k)) >= n) return label(-1);
        return label((i*n+j)*n+k);
    };
    forAll(alpha, celli)
    {
        const label idx = bin(mesh.C()[celli]);
        if (idx<0) continue;
        vol[idx] += mesh.V()[celli];
        solid[idx] += (1-alpha[celli])*mesh.V()[celli];
        coeff[idx] += K[celli];
        impulse[idx] += Ut[celli];
    }
    reduce(vol, sumOp<scalarField>());
    reduce(solid, sumOp<scalarField>());
    reduce(coeff, sumOp<scalarField>());
    reduce(impulse, sumOp<vectorField>());
    forAll(alpha, celli)
    {
        const label idx = bin(mesh.C()[celli]);
        if (idx<0) continue;
        alpha[celli] = 1 - solid[idx]/vol[idx];
        K[celli] = coeff[idx]*mesh.V()[celli]/vol[idx];
        Ut[celli] = impulse[idx]*mesh.V()[celli]/vol[idx];
    }
}
alphac = max(alphac, alphacMin);
// Exponential time average of volume occupancy limits pressure pulses
// from the discontinuous motion of finite statistical parcels across cells.
if (width > 0)
{
    const scalar blend = runTime.controlDict().getOrDefault<scalar>("blend", 0.05);
    alphac = blend*alphac + (1-blend)*alphac.oldTime();
}
