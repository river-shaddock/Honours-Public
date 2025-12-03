%% needs work



% -------------------------
% Advection-diffusion (axisymmetric) - PDE Toolbox
% Steady: rho*cp*(u·∇T) = ∇·(k∇T) + Q
% -------------------------
R = 0.05;      % radius [m]
H = 0.10;      % height [m]
k = 200;       % thermal conductivity [W/m-K]
rho = 7800;    % density [kg/m^3]
cp = 500;      % cp [J/kg-K]
Q = 1e6;       % volumetric heat [W/m^3]
T_outer = 300; % Dirichlet at r=R

% Known velocity field (functions of location.x = r, location.y = z)
% Example: simple axial flow profile (replace with your data)
ur_fun = @(r,z) 0.*r;                           % radial velocity [m/s]
uz_fun = @(r,z) 0.01*(1 - (r/R).^2);            % axial velocity [m/s]

% Create PDE model for scalar PDE
model = createpde(1);

% Geometry: rectangle in r-z plane
gd = [3;4; 0;R;R;0; 0;0;H;H]; % rectangle polygon
g = decsg(gd);
geometryFromEdges(model,g);

% Coefficients: m=0,d=0,c=k,a=0,f=@fcoeff
specifyCoefficients(model,'m',0,'d',0,'c',k,'a',0,'f',@fcoeff);

% Boundary conditions:
% Edge numbering: use pdegplot to inspect if unsure.
% Here we assume:
%  - Edge 1 (r=0): symmetry -> zero flux (Neumann with g=0)
%  - Edge 2 (r=R): Dirichlet temperature
%  - Edges 3,4 (z boundaries): insulated (zero flux)
applyBoundaryCondition(model,'neumann','Edge',1,'g',0,'q',0);
applyBoundaryCondition(model,'dirichlet','Edge',2,'u',T_outer);
applyBoundaryCondition(model,'neumann','Edge',[3,4],'g',0,'q',0);

% Mesh
generateMesh(model,'Hmax',R/40);

% Solve (steady)
result = solvepde(model);
T = result.NodalSolution;

% Plot
pdeplot(model,'XYData',T,'Contour','on'); axis equal
xlabel('r (m)'); ylabel('z (m)'); title('Temperature (K)');

% -------------------------
% f-coefficient function
% -------------------------
function f = fcoeff(location,state)
    % Inputs:
    %  location.x = r, location.y = z (arrays)
    %  state.ux, state.uy are dT/dr, dT/dz (same size)
    % Output:
    %  f must be column vector same length as location.x

    % Parameters (capture from parent workspace)
    % (Using nested function would let you access them directly;
    %  here we read from base workspace for clarity.)
    k = evalin('base','k');
    rho = evalin('base','rho');
    cp  = evalin('base','cp');
    Q   = evalin('base','Q');
    R   = evalin('base','R');
    ur_fun = evalin('base','ur_fun');
    uz_fun = evalin('base','uz_fun');

    r = location.x;
    % gradients from state
    Tx = state.ux;   % dT/dr
    Ty = state.uy;   % dT/dz

    % evaluate velocity at quadrature points
    ur = ur_fun(r, location.y);
    uz = uz_fun(r, location.y);

    % avoid singular r=0 division (set 1/r -> 0 at axis because limiting term k/r * T_r -> k * derivative limit)
    invr = zeros(size(r));
    idx = r>0;
    invr(idx) = 1./r(idx);

    % assemble f = Q + k*(1/r)*T_r - rho*cp*(u_r*T_r + u_z*T_z)
    f = Q + k.*(invr .* Tx) - rho*cp.*( ur.*Tx + uz.*Ty );
    % ensure column
    f = f(:);
end
