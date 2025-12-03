function [model] = heqGenMeshAxisymmetricCylinder(r,h,n)
%heqGenMeshAxisymmetriCylinder generates a mesh with an axisymmetric
%cylinder domain
arguments (Input)
    r
    h
    n=10
end

arguments (Output)
    model
end

rect = [3 4 0 r r 0 0 0 h h]';
model = femodel(AnalysisType="thermalTransient",Geometry=decsg(rect));
model.PlanarType = "axisymmetric";
model = generateMesh(model,Hmax=h/n);

end