function [result] = heqSolve1D(model,tlist,ic,NameValueArgs)
%Solves heat equation on 1d domain with given 
arguments (Input)
    model
    tlist
    ic
    NameValueArgs.bcLeft = []
    NameValueArgs.bcRight = []
    NameValueArgs.loadLeft = []
    NameValueArgs.loadRight = []
end

arguments (Output)
    result
end

model.FaceIC = ic;

if ~isempty(NameValueArgs.bcLeft)
    model.EdgeBC(4) = NameValueArgs.bcLeft;
end
if ~isempty(NameValueArgs.bcRight)
    model.EdgeBC(2) = NameValueArgs.bcRight;
end
if ~isempty(NameValueArgs.loadLeft)
    model.EdgeLoad(4) = NameValueArgs.loadLeft;
end
if ~isempty(NameValueArgs.loadRight)
    model.EdgeLoad(2) = NameValueArgs.loadRight;
end

result = solve(model,tlist);

end