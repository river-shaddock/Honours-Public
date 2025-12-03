S_A = 15;
T = 2.5;
OmegaT = 0.2;
omega = 0.1;
OmegaC = 0.2435;
zMax = 0.1;
n = 1001;

OmegaD = omega + OmegaT;
s = OmegaC / OmegaD;
nu = SW_Kviscosity(T,'C',S_A,'ppt');
delta = sqrt(nu/OmegaD);

[zeta, f, g, h] = oneDiscNondim(s,zMax/delta,n);

u = @(r,z) r*OmegaD.*interp1(zeta,f,z/delta);
v = @(r,z) r*OmegaD.*interp1(zeta,g-1,z/delta);
w = @(z) sqrt(OmegaD*nu).*interp1(zeta,h,z/delta);

z = linspace(0,0.05,n);
r = linspace(0,0.25,100);
[R,Z] = meshgrid(r,z);
U = u(R,Z);
V = v(R,Z);
W = w(z);

Z_mm = Z*1000;
R_mm = R*1000;
U_mm = U*1000;
V_mm = V*1000;
W_mm = W*1000;


t = tiledlayout(2,1);
t.TileSpacing = "tight";
t.Padding = "compact";

ax1 = nexttile;
contourf(R_mm,-Z_mm,U_mm)
colorbar
axis equal
ylim([-30 0])
% xlabel('r (mm)')
ylabel('z (mm)')
title('U_r (mm/s)')

ax2 = nexttile;
contourf(R_mm,-Z_mm,V_mm)
colorbar
axis equal
ylim([-30 0])
xlabel('r (mm)')
ylabel('z (mm)')
title('U_\theta (mm/s)')

linkaxes([ax1 ax2],'x')

theme(gcf,"light")
set(gcf, 'color', 'none');
exportgraphics(gcf,'components.pdf',Resolution=300,ContentType='vector',BackgroundColor="none")