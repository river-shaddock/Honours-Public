function [zeta,f,g,h,gPrime,hPrime] = oneDiscNondim(s,zetaMax,n)

arguments
    s 
    zetaMax = 20
    n = 1000
end

xmesh = linspace(0,zetaMax,n);
solinit = bvpinit(xmesh,@(z) guess(z,s));

sol = bvp4c(@(z,y) bvpfcn(z,y,s), @(ya,yb) bcfcn(ya,yb,s), solinit);
yGrid = deval(sol,xmesh);

zeta = xmesh;

h = yGrid(1,:);
g = yGrid(4,:);
% f = -gradient(h,zeta)/2;

hPrime = yGrid(2,:);
f = -hPrime/2;
gPrime = yGrid(5,:);

function dydz = bvpfcn(~,y,s)
    dydz = [
        y(2)
        y(3)
        -1/2*y(2).^2 + y(1)*y(3) + 2*y(4).^2 - 2*s.^2
        y(5)
        y(1)*y(5) - y(2)*y(4)
    ];

end

function res = bcfcn(ya,yb,s)
    res = [
        ya(1)
        ya(2)
        ya(4)-1
        yb(2)
        yb(4)-s
    ];
end

function g = guess(z,s)
    g = [
        (1-s)*(-1 + exp(-z) + z*exp(-z))
        -(1-s)*z*exp(-z)
        (1-s)*(-exp(-z) + z*exp(-z))
        s + (1-s)*exp(-z)
        -(1-s)*exp(-z)
    ];

end

end