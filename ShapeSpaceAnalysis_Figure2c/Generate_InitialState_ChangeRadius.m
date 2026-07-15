%Initial state in the absence of activity
clear;
clc;
close all;

%%%%%%%%% geometric parameters %%%%%%%%%%%%%%%%%%%%%%%%%
ri = 1e-3;                        % minimum radius to avoid singularity
R0 = 0.82;                        % cell radius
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
m1 = 0;
xi1 = 0;                           % active length
xi2 = 0;                           % active length

%%%%%%%%% elastic properties of the surface %%%%%%%%%%%
ka = 0.2;                          % kappa in Table S3.  Bending rigidity of the surfacce 
la = 0;                            % passive tension

%%%%%%%%% bvp4c parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
RTol = 1e-5;                       % relative tolerence
Nmax = 50000;                      % maximum iteration steps

%%%%%%%%% initial guess of the lagrangian multipliers %%%%
h0 = R0.*pi;                       % total arclength
pre0 = (la+2.*xi2/R0)/R0;          % pressure difference (volume conservation)
v0 = 0;                            % translational velocity
%%%%%%%%  Confinement   %%%%%%%%%%%%%%%%%%%%%%%

b0 = 1;                            % minor axis of confinement
a0 = 1.5.*b0;                      % major axis of confinement
Ratio = a0/b0;                     % aspect ratio
Sp = 50;                           % w_p in Table S3
Vext = 0.1;                        % P_0 in Table S3
Vr = 10;
vshell = 2/3.*a0.*b0^2;            % volume of confined shell
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

DIR = [pwd,'/data/'];
filename = [DIR,'Shape_SteadyState_ChangeShell',...
   '_ka_',num2str(ka),...
   '_R0_',num2str(R0),...
   '_mu_',num2str(mu),...
   '_mub_',num2str(mub),...
   '_Ga1_',num2str(Ga1),...
   '_Ga2_',num2str(Ga2),...
   '_Aspect_',num2str(Ratio),'.mat'];

%%%%%%%% Initial guess of the surface shape and motor concentration %%%%%%
%%%%%%%% The shape is spherical. The motor concentration is uniform %%%%%%
uc = linspace(0,1,101);
r0c = ri+R0*sin(uc*pi);
z0c = R0*(cos(uc*pi));
p0c = uc*pi;
h0c = R0*pi*ones(size(uc));
sig0c = sigeq*ones(size(uc));
yeq = @(u,y,para)shapef(u,y,para,ka,la,ksig,sigeq,m0,m1,mu,mub,Ga1,Ga2,Sig0,xi1,xi2,Di,a0,b0,Sp,Vext,Vr);
ybc = @(ya,yb,para)twobcf(ya,yb,para,ka,ri,vol0);
opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax);
yinit = @(u) guessf(u,ka,R0,ri,sigeq);
% Find the first solution
solinit = bvpinit(linspace(0,1,100),yinit,[h0,pre0,v0]);
sol = bvp5c(yeq,ybc,solinit,opts);

%%%%%%%% Reduce the shell size with constant cell radius %%%%%%%%%%%%%%%%%
j = 0;
dr = 0.0005;
    for ratio = 1:-dr:0.725
        aa = a0*ratio;
        bb = b0*ratio;
        vcon = 2/3.*bb.^2.*aa;
        Vratio = vol0./vcon;
        [aa,bb,R0,Vratio]
        yeq = @(u,y,para)shapef(u,y,para,ka,la,ksig,sigeq,m0,m1,mu,mub,Ga1,Ga2,Sig0,xi1,xi2,Di,aa,bb,Sp,Vext,Vr);
        ybc = @(ya,yb,para)twobcf(ya,yb,para,ka,ri,vol0);
        opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax);
        sol0 = sol;
        sol = bvp5c(yeq,ybc,sol,opts);

        if sol.stats.maxerr > RTol
            break;
        else
            j = j+1;
            sol_all{j,1} = aa;
            sol_all{j,2} = bb;
            sol_all{j,3} = R0;
            sol_all{j,4} = sol;
            sol_all{j,5} = Vratio;
            save(filename,'sol_all');
        end
    end
    
    %%%%%%%% Reduce cell radius with constant volume ratio %%%%%%%%%%%%%%%%
    load(filename);
    Vratio = 0.869;                 % reference volume ratio (vol0/vshell)
    [~,I] = min(abs(cell2mat(sol_all(1:end,5))-Vratio));
    a0 = sol_all{I,1};
    b0 = sol_all{I,2};
    Vratio = sol_all{I,5};
    sol = sol_all{I,4};
    filename = [DIR,'Shape_SteadyState_ChangeRadius',...
        '_ka_',num2str(ka),...
        '_Vratio_',num2str(Vratio),...
        '_mu_',num2str(mu),...
        '_mub_',num2str(mub),...
        '_Ga1_',num2str(Ga1),...
        '_Ga2_',num2str(Ga2),...
        '_Aspect_',num2str(Ratio),'.mat'];
    sol_all = cell(1,5);
    j = 0;
    dr = 0.01;
    for ratio = 1:dr:5
        aa = a0*ratio;
        bb = b0*ratio;
        RR = R0*ratio;
        vol0 = 2/3.*RR^3;
        vcon = 2/3.*bb.^2.*aa;
        [aa,bb,RR]
        yeq = @(u,y,para)shapef(u,y,para,ka,la,ksig,sigeq,m0,m1,mu,mub,Ga1,Ga2,Sig0,xi1,xi2,Di,aa,bb,Sp,Vext,Vr);
        ybc = @(ya,yb,para)twobcf(ya,yb,para,ka,ri,vol0);
        opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax);
        sol0 = sol;
        sol = bvp5c(yeq,ybc,sol,opts);

        if sol.stats.maxerr > RTol
            break;
        else
            j = j+1;
            sol_all{j,1} = aa;
            sol_all{j,2} = bb;
            sol_all{j,3} = RR;
            sol_all{j,4} = sol;
            sol_all{j,5} = Vratio;
            save(filename,'sol_all');
        end
    end
