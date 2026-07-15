clear;
clc;
close all;
%%%%%%%%% geometric parameters %%%%%%%%%%%%%%%%%%%%%%%%%
ri = 1e-3;                        % minimum radius to avoid singularity
R0 = 1.18;                        % cell radius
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
m0 = 0;
m1 = 2;
xi1 = 10;                           % active length
xi2 = -1;                           % active length

%%%%%%%%% elastic properties of the surface %%%%%%%%%%%
ka = 0.2;                          % kappa in Table S3.  Bending rigidity of the surfacce 
la = 0;                            % passive tension
%%%%%%%%% bvp4c parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
RTol = 1e-3;                       % relative tolerence
Nmax = 50000;                      % maximum iteration steps
T = 50;
dt = 0.001;

% Load the steady state solution as the beginning of the dynamics
filename = ('./data/Shape_SteadyState_ChangeShell_ka_0.2_R0_1.18_mu_1_mub_0_Ga1_0_Ga2_4_Aspect_1.5.mat');
load(filename);
Vratio = 0.869045;                 % reference volume ratio (vol0/vshell)
[~,I] = min(abs(cell2mat(sol_all(1:end,5))-Vratio));
sol = sol_all{I,4};
sol.parameters = [sol.parameters(1); sol.parameters(2)];

%%%%%%%%  Confinement   %%%%%%%%%%%%%%%%%%%%%%%
aa = sol_all{I,1};                 % major axis of confinement
bb = sol_all{I,2};                 % minor axis of confinement
vshell = 2/3.*aa.*bb^2;            % volume of confined shell
Sp = 50;                           % w_p in Table S3
Vext = 0.1;                        % P_0 in Table S3
volRatio = sol_all{I,5};

Tr = 0:0.01:T;
sol_all = cell(1,3);
% Save the data in the following file
filename = ['./data/','Shape_Constraint_SymmetricDivision',...
    '_ka_',num2str(ka),...
    '_R0_',num2str(R0),...
    '_mu_',num2str(mu),...
    '_mub_',num2str(mub),...
    '_Ga1_',num2str(Ga1),...
    '_Ga2_',num2str(Ga2),...
    '_xi1_',num2str(xi1),...
    '_xi2_',num2str(xi2),...
    '_a0_',num2str(aa),...
    '_b0_',num2str(bb),...
    '_Vratio_',num2str(volRatio),'.mat'];

%%%%%%%%%%% Add Random Concentration %%%%%%%%%%%%%%
    sigma = sigeq;
    dsigma = 0;
    se = 1;
    rng(se);
    ran = 0.02*rand(1,10)-0.01;
    sol0 = sol;
    uc = sol.x;
for n=1:1:10
    sigma = sigma+ran(n)*cos(n*uc*pi);
    dsigma = dsigma-n*pi*ran(n)*sin(n*uc*pi);
end
    sol.y(9,:) = sigma;
    sol.y(10,:) = dsigma;
    t = 0;
    r0c = sol.y(3,:);
    z0c = sol.y(4,:);
    p0c = sol.y(1,:);
    h0c = sol.y(12,:);
    sig0c = sol.y(9,:);
    yeq = @(u,y,para)shapef(u,y,para,ka,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m0,m1,xi1,xi2,Di,aa,bb,Vext,Sp,uc,r0c,z0c,p0c,h0c,sig0c,dt);
    ybc = @(ya,yb,para)twobcf(ya,yb,para,ka,ri,vol0);
    jach = @(u,y,para) jac(u,y,para,ka,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m0,m1,xi1,xi2,Di,aa,bb,Vext,Sp,uc,r0c,z0c,p0c,h0c,sig0c,dt);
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

%%%%%%%%%%%%% Dynamic Simulation Start %%%%%%%%%%%%%%%%%%
    j = 1;
    m1 = 0;
while t<T
    t = t+dt
    para = sol.parameters;
    uc = linspace(0,1,501);
    soly = deval(sol,uc);
    r0c = soly(3,:);
    z0c = soly(4,:);
    p0c = soly(1,:);
    h0c = soly(12,:);
    sig0c = soly(9,:);
    sol0 = sol;
    yeq = @(u,y,para)shapef(u,y,para,ka,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m0,m1,xi1,xi2,Di,aa,bb,Vext,Sp,...
        uc,r0c,z0c,p0c,h0c,sig0c,dt);
    ybc = @(ya,yb,para)twobcf(ya,yb,para,ka,ri,vol0);
    jach = @(u,y,para) jac(u,y,para,ka,la,ksig,sigeq,mu,mub,Ga1,Ga2,Sig0,m0,m1,xi1,xi2,Di,aa,bb,Vext,Sp,...
        uc,r0c,z0c,p0c,h0c,sig0c,dt);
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

    if sol.stats.maxerr > RTol && dt == 0.01
        dt = 0.001;
        Tr = 0:0.01:T;
        sol = sol_all{j,2};
        t = sol_all{j,1};         

    else
        if min(abs(Tr-t))<0.5*dt && sol.stats.maxerr < RTol
            j = j+1;
            sol_all{j,1} = t;
            sol_all{j,2} = sol;
            sol_all{j,3} = vn;
            save(filename,'sol_all')
        end
    end

end




