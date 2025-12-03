function [result] = heqSolveAxisymmetricCylinder(model,tlist,ic,NameValueArgs)
%UNTITLED7 Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    model
    tlist
    ic
    NameValueArgs.bcBottom = edgeBC()
    NameValueArgs.bcTop = edgeBC()
    NameValueArgs.bcOuter = edgeBC()
    NameValueArgs.loadBottom = edgeLoad()
    NameValueArgs.loadTop = edgeLoad()
    NameValueArgs.loadOuter = edgeLoad()
end

arguments (Output)
    result
end


model.FaceIC = ic;
model.EdgeBC(1) = NameValueArgs.bcBottom;
model.EdgeBC(3) = NameValueArgs.bcTop;
model.EdgeBC(2) = NameValueArgs.bcOuter;
model.EdgeLoad(1) = NameValueArgs.loadBottom;
model.EdgeLoad(3) = NameValueArgs.loadTop;
model.EdgeLoad(2) = NameValueArgs.loadOuter;

result = solve(model,tlist);


end