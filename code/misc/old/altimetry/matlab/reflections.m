S = [2 0 -1];
R = [-2 0 -1];

p = [1 0 0];

r = 1.5;
n = 100;
[X,Y] = meshgrid(linspace(-r,r,n),linspace(-r,r,n));
Z = zeros(size(X));

Mxy = arrayfun(@(x,y,z) findgrad(S,R,[x,y,z]),X,Y,Z);

subplot(1,2,1)
imagesc([-r,r],[-r,r],real(Mxy))
title('Mx')

subplot(1,2,2)
imagesc([-r,r],[-r,r],imag(Mxy))
title('My')