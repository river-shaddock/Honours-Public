function [result] = heq_dirichlet(L,tlist,IC,boundaryTemp,Hmax)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    L
    tlist
    IC
    boundaryTemp = 0
    Hmax = L/100
end

arguments (Output)
    result
end

W = 1e-6;
k = 2.3;
rho = 918;
cp = 2050;

R = [3 4 0 L L 0 0 0 W W]';
model = femodel(AnalysisType="thermalTransient",Geometry=decsg(R));

model.MaterialProperties = materialProperties( ...
ThermalConductivity=k, ...
MassDensity=rho, ...
SpecificHeat=cp);

model.FaceIC = IC;
model.EdgeBC(4) = edgeBC(Temperature=boundaryTemp);

mesh = generateMesh(model,Hmax=Hmax);

result = solve(mesh,tlist);
end