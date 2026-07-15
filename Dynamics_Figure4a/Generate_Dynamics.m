clear;
clc;
close all;
%%%%%%%%% geometric parameters %%%%%%%%%%%%%%%%%%%%%%%%%
ri = 1e-3;                        % minimum radius to avoid singularity
R0 = 2.7;                        % cell radius
vol0 = 2/3.*R0^3;                 %Conserved volume of the cell/(2*pi) 
%%%%%%%%%% viscosity and friction %%%%%%%%%%%%%%%%%%%%%%
etab = 1;                         % bulk viscosity
etas = 1;                         % shear viscosity
mu = etas;                        % Related with etas and etab in Table S3 via  mu = etas
mub = (etab-etas)/2;              % Related with etas and etab in Table S3 via  mub = (etab-etas)/2
Ga1 = 0;
Ga2 = 4;                          % Tangential friction coefficient
%Rh = sqrt(etab/Ga2);
%%%%%%%%%% motor dynamics and active stress %%%%%%%%%%%  
sigeq = 1;                        % equilibrium concentration
ksig = 1;                         % turnover rate
Sig0 = 1;                         % saturation concentration
Di = 1;                           % diffusion constant
m = 2;
xi1 = 10;                           % active length
xi2 = -1;                           % active length
%%%%%%%%% elastic properties of the surface %%%%%%%%%%%
kappa0 = 0.2;
kappa1 = 0.02;                      % kappa in Table S3.  Bending rigidity of the surfacce 
ksp = 300;
u0 = 0.465;
la = 0;                            % passive tension
%%%%%%%%% bvp4c parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
RTol = 1e-3;                       % relative tolerence
Nmax = 50000;                      % maximum iteration steps
T = 50;
dt = 0.001;

%%%%%%%%%% Load the steady state solution as the beginning of the dynamics %%%%%%%%%%
filename = ('./data/Shape_SteadyState_ChangeShell_ka_0.2_R0_2.7_mu_1_mub_0_Ga1_0_Ga2_4_Aspect_1.5.mat');
load(filename);
Vratio = 0.869;                    % reference volume ratio (vol0/vshell)
[M,I] = min(abs(cell2mat(sol_all(1:end,5))-Vratio));
sol = sol_all{I,4};
sol.parameters = [sol.parameters(1); sol.parameters(2)];
%%%%%%%%  Confinement   %%%%%%%%%%%%%%%%%%%%%%%
a = sol_all{I,1};                  % major axis of confinement
b = sol_all{I,2};                  % minor axis of confinement
sp = 50;                           % w_p in Table S3
Vext = 0.1;                        % P_0 in Table S3

% Save the data in the following file
filename = ['./data/Shape_Constraint_RegulatedDivision',...
   '_kappa0_',num2str(kappa0),...
   '_kappa1_',num2str(kappa1),...
   '_ksp_',num2str(ksp),...
   '_u0_',num2str(u0),...
   '_R0_',num2str(R0),...
   '_mu_',num2str(mu),...
   '_mub_',num2str(mub),...
   '_Ga1_',num2str(Ga1),...
   '_Ga2_',num2str(Ga2),...
   '_xi1_',num2str(xi1),...
   '_xi2_',num2str(xi2),...
   '_a_',num2str(a),...
   '_b_',num2str(b),'.mat'];
Tr = 0:0.01:T;
sol_all = cell(1,3);

%%%%%%%%%%% Add Random Concentration %%%%%%%%%%%%%%
    t = 0;
    se = 1;
    sigma = sigeq;
    dsigma = 0;
    rng(se);
    ran = 0.02*rand(1,10)-0.01;
    sol0 = sol;
    u0c = sol.x;
for n=1:1:10
    sigma = sigma+ran(n)*cos(n*u0c*pi);
    dsigma = dsigma-n*pi*ran(n)*sin(n*u0c*pi);
end
    sol.y(9,:) = sigma;
    sol.y(10,:) = dsigma;
    uc = linspace(0,1,201);
    soly = deval(sol,uc);
    r0c = soly(3,:);
    z0c = soly(4,:);
    p0c = soly(1,:);
    h0c = soly(12,:);
    sig0c = soly(9,:);
    yeq = @(u,y,para)shapef(u,y,para,kappa0,kappa1,ksp,u0,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m,xi1,xi2,Di,a,b,Vext,sp,uc,r0c,z0c,p0c,h0c,sig0c,dt);
    ybc = @(ya,yb,para)twobcf(ya,yb,para,kappa0,ri,vol0);
    jach = @(u,y,para) jac(u,y,para,kappa0,kappa1,ksp,u0,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m,xi1,xi2,Di,a,b,Vext,sp,uc,r0c,z0c,p0c,h0c,sig0c,dt);
    opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax,'FJacobian',jach,'Vectorized','on');
    sol = bvp5c(yeq,ybc,sol,opts);
    uc = sol.x;
    yc = deval(sol,uc);
    rc = yc(3,:);
    zc = yc(4,:);
    pc = yc(1,:);
    y0 = deval(sol0,uc);
    r0c = y0(3,:);
    z0c = y0(4,:);
    dr = (rc - r0c)/dt;
    dz = (zc - z0c)/dt;
    psi = pc;
    vn = cos(psi).*dz + sin(psi).*dr;
    sol_all{1,1} = t;
    sol_all{1,2} = sol;
    sol_all{1,3} = vn;
    save(filename,'sol_all')

    j = 1;
    m = 0;
    %%%%%%%%%%%%% Dynamic Simulation Start %%%%%%%%%%%%%%%%%%
while t < T
    t = t +dt
    uc = linspace(0,1,501);
    soly = deval(sol,uc);
    r0c = soly(3,:);
    z0c = soly(4,:);
    p0c = soly(1,:);
    h0c = soly(12,:);
    sig0c = soly(9,:);
    sol0 = sol;
    yeq = @(u,y,para)shapef(u,y,para,kappa0,kappa1,ksp,u0,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m,xi1,xi2,Di,a,b,Vext,sp,uc,r0c,z0c,p0c,h0c,sig0c,dt);
    ybc = @(ya,yb,para)twobcf(ya,yb,para,kappa0,ri,vol0);
    jach = @(u,y,para) jac(u,y,para,kappa0,kappa1,ksp,u0,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m,xi1,xi2,Di,a,b,Vext,sp,uc,r0c,z0c,p0c,h0c,sig0c,dt);
    opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax,'FJacobian',jach,'Vectorized','on');
    sol = bvp5c(yeq,ybc,sol,opts);
    uc = sol.x;
    yc = deval(sol,uc);
    rc = yc(3,:);
    zc = yc(4,:);
    pc = yc(1,:);
    y0 = deval(sol0,uc);
    r0c = y0(3,:);
    z0c = y0(4,:);
    dr = (rc - r0c)/dt;
    dz = (zc - z0c)/dt;
    psi = pc;
    vn = cos(psi).*dz + sin(psi).*dr;

    if min(abs(Tr-t))<0.5*dt && sol.stats.maxerr < RTol
        j = j+1;
        sol_all{j,1} = t;
        sol_all{j,2} = sol;
        sol_all{j,3} = vn;
        save(filename,'sol_all')
    end

end

