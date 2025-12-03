function [times,T_top] = top_timeseries(result)
%UNTITLED6 Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    result
end

arguments (Output)
    times
    T_top
end

nodes = result.Mesh.Nodes;
x = nodes(1,:)';

[~, sortIdx] = sort(x);

times = result.SolutionTimes;
T = result.Temperature(sortIdx,:);
T_top = T(end,:);

end