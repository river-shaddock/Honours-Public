function [tlist1,tlist2,tlist3,result1,result2,result3] = heq_combination(L,t_switch,t_end,IC,liquidus,Hmax,h_top,h_bottom,T_amb,h_water,T_water)
%UNTITLED7 Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    L
    t_switch
    t_end
    IC
    liquidus = 0
    Hmax = L/100
    h_top = 2.5
    h_bottom = 5
    T_amb = 20
    h_water = 20
    T_water = 3
end

arguments (Output)
    tlist1
    tlist2
    tlist3
    result1
    result2
    result3

end

tlist1 = linspace(0,t_switch,300);
result1 = heq_convection(L,tlist1,IC,Hmax,h_bottom,h_top,T_amb,T_amb);
IC2 = faceIC(Temperature=result1);

nodes = result1.Mesh.Nodes;
x = nodes(1,:);
[~, sortIdx] = sort(x);

checksteps = 10;
step = (t_end - t_switch)/checksteps;
atliquidus = false;
stepnum = 1;

while ~atliquidus
    tlist2 = linspace(t_switch,t_switch+step*stepnum,100);
    result2 = heq_convection(L,tlist2,IC2,Hmax,h_water,h_top,T_water,T_amb);
    T2 = result2.Temperature(sortIdx,:);
    if T2(end,end) > liquidus
        atliquidus = true;
    else
        stepnum = stepnum + 1;
    end
end

tlist3 = linspace(t_switch+step*stepnum,t_end,300);
IC3 = faceIC(Temperature=result2);
result3 = heq_dirichlet_convection(L,tlist3,IC3,liquidus,Hmax,h_top,T_amb);

end