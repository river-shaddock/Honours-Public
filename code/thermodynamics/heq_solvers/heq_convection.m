function [result] = heq_convection(L,tlist,IC,Hmax,h_bottom,h_top,T_amb_bottom,T_amb_top)
%UNTITLED4 Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    L
    tlist
    IC
    Hmax = L/100
    h_bottom = 5
    h_top = 2.5
    T_amb_bottom = 20
    T_amb_top = 20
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
model.EdgeLoad(4) = edgeLoad("ConvectionCoefficient",h_bottom,"AmbientTemperature",T_amb_bottom);
model.EdgeLoad(2) = edgeLoad("ConvectionCoefficient",h_top,"AmbientTemperature",T_amb_top);

mesh = generateMesh(model,Hmax=Hmax);

result = solve(mesh,tlist);

end