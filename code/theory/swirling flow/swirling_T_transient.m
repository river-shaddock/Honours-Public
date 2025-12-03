S_A = 15;
T_amb = 2.5;
OmegaT = 0.2;
omega = 0.1;
OmegaC = 0.15;
zMax = 0.1;
n = 1001;
alpha = SW_Diffusivity(T_amb,'C',S_A,'ppt');

OmegaD = omega + OmegaT;
s = OmegaC / OmegaD;
nu = SW_Kviscosity(T_amb,'C',S_A,'ppt');
delta = sqrt(nu/OmegaD);

[zeta, f, g, h] = oneDiscNondim(s,zMax/delta,n);

u = @(r,z) r*OmegaD.*interp1(zeta,f,z/delta);
v = @(r,z) r*OmegaD.*interp1(zeta,g-1,z/delta);
w = @(z) sqrt(OmegaD*nu).*interp1(zeta,h,z/delta);

fcoeff = @(location,state) -location.x.*(u(location.x,location.y).*state.ux +w(location.y).*state.uy);

R = 0.25;
H = 0.1;

model = createpde(1);
gd = [3;4; 0;R;R;0; 0;0;H;H]; % rectangle polygon
g = decsg(gd);
geometryFromEdges(model,g);
specifyCoefficients(model,m=0,c=@(location,state) alpha.*location.x, ...
    d=@(location,state) location.x,a=0,f=fcoeff);


setInitialConditions(model,T_amb);

applyBoundaryCondition(model,"neumann",Edge=4);
applyBoundaryCondition(model,"dirichlet",Edge=3,r=0);
applyBoundaryCondition(model,"dirichlet",Edge=1,r=T_amb);

generateMesh(model,Hmax=R/50);

tlist = linspace(0,100,100);

results = solvepde(model,tlist);


