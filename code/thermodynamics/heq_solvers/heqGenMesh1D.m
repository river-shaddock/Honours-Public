function [mesh] = heqGenMesh1D(L,n)
%Generates a 1D thermalTransient mesh of length L and with at least n
%cells.
arguments (Input)
    L
    n
end

arguments (Output)
    mesh
end

W = 1e-6;
R = [3 4 0 L L 0 0 0 W W]';
m = femodel(AnalysisType="thermalTransient",Geometry=decsg(R));
mesh = generateMesh(m,Hmax=L/n);

end