function [Xout,Yout] = exterioroutline(X,Y,n,theta0)

Xout = zeros(n,1);
Yout = zeros(n,1);
Xm = mean(X);
Ym = mean(Y);

angle = atan2(Y-Ym,X-Xm);
magnitude = sqrt((X-Xm).^2 + (Y-Ym).^2);
% XY = [reshape(X,[],1);reshape(Y,[],1)];

angle_tolerance = 2*pi / n / 2;

i = 1;
for theta = linspace(theta0,theta0+2*pi,n)
    mask = abs(mod((angle-theta),2*pi)) < angle_tolerance;
    [~, idx] = max(magnitude.*mask);
    Xout(i) = X(idx);
    Yout(i) = Y(idx);
    i = i + 1;
end