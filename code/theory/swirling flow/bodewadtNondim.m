function [zeta,f,g,h,gPrime,hPrime] = bodewadtNondim(zetaMax,n)

arguments
    zetaMax = 20
    n = 1000
end

xmesh = linspace(0,zetaMax,n);
solinit = bvpinit(xmesh,@(z) guess(z));

sol = bvp4c(@(z,y) bvpfcn(z,y), @(ya,yb) bcfcn(ya,yb), solinit);
yGrid = deval(sol,xmesh);

zeta = xmesh;

h = yGrid(1,:);
g = yGrid(4,:);
% f = -gradient(h,zeta)/2;

hPrime = yGrid(2,:);
f = -hPrime/2;
gPrime = yGrid(5,:);

function dydz = bvpfcn(~,y)
    dydz = [
        y(2)
        y(3)
        -1/2*y(2).^2 + y(1)*y(3) + 2*y(4).^2 - 2
        y(5)
        y(1)*y(5) - y(2)*y(4)
    ];

end

function res = bcfcn(ya,yb)
    res = [
        ya(1) % h(0) = 0
        ya(2) % h'(0) = 0
        ya(4) % g(0) = 0
        yb(2) % h'(infty) = 0
        yb(4)-1 % g(infty) = s
    ];
end

function g = guess(z)
    g = [
        1-exp(-z)
        exp(-z)
        -exp(-z)
        1-exp(-z)
        exp(-z)
    ];

end

end