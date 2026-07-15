% Exemplary computation of a shape solution branch
% Red curve with dimensionless cell size R0 = 2 in Figure 2E
clear;
close all;
clc;
%%%%%%%%% geometric parameters %%%%%%%%%%%%%%%%%%%%%%%%%
ri = 1e-3;                        % minimum radius to avoid singularity
R0 = 1;                        % cell radius

%%%%%%%%%% viscosity and friction %%%%%%%%%%%%%%%%%%%%%%
etab = 1;                         % bulk viscosity
etas = 1;                         % shear viscosity
mu = etas;                        % Related with etas and etab in Table S3 via  mu = etas
mub = (etab-etas)/2;              % Related with etas and etab in Table S3 via  mub = (etab-etas)/2
Ga1 = 0;
Ga2 = 4;                          % Tangential friction coefficient
Lh = sqrt(etab/Ga2);

%%%%%%%%%% motor dynamics and active stress %%%%%%%%%%%  
sigeq = 1;                        % equilibrium concentration
ksig = 1;                         % turnover rate
Sig0 = 1;                         % saturation concentration
Di = 1;                           % diffusion constant
m0 = 0;
m1 = 0;
xi10 = 10;                           % active length
xi20 = -1;                           % active length

%%%%%%%%% elastic properties of the surface %%%%%%%%%%%
ka = 0.2;                          % kappa in Table S3.  Bending rigidity of the surfacce 
la = 0;                            % passive tension

%%%%%%%%% bvp4c parameters %%%%%%%%%%%%%%%%%%%%%%%%%%%%
RTol = 1e-5;                       % relative tolerence
Nmax = 50000;                      % maximum iteration steps

%%%%%%%  Load the steady state solution as the beginning of solution branch %%%%%%%%%
filename = ('./data/Shape_SteadyState_ChangeRadius_ka_0.2_Vratio_0.86956_mu_1_mub_0_Ga1_0_Ga2_4_Aspect_1.5.mat');
load(filename);
[~,I] = min(abs(cell2mat(sol_all(1:end,3))-R0));         % reference cell radius
sol = sol_all{I,4};
sol.parameters = [sol.parameters(1); sol.parameters(2);0];

%%%%%%%%  Confinement   %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
a = sol_all{I,1};                 % major axis of confinement
b = sol_all{I,2};                 % minor axis of confinement
AR = a/b;                        % aspect ratio of confinement
Sp = 50;                           % w_p in Table S3
Vext = 0.1;                        % P_0 in Table S3
Vr = 10;
vshell = 2/3.*a.*b^2;            % volume of confined shell
%%%%%%%%% Geometric parameters %%%%%%%%%%%%%%%%%%%%%%%%%
R0 = sol_all{I,3};
vol0 = 2/3*R0^3;                   % Conserved volume of the cell/(2*pi) 
volRatio = vol0/vshell;            % Volume ratio

%%%%%%%%% Save the data in the following file
filename = ['./data/','Shape_Constraint_BranchProlate',...
    '_ka_',num2str(ka),...
    '_R0_',num2str(R0),...
    '_mu_',num2str(mu),...
    '_mub_',num2str(mub),...
    '_Ga1_',num2str(Ga1),...
    '_Ga2_',num2str(Ga2),...
    '_a0_',num2str(a),...
    '_b0_',num2str(b),...
    '_Aspect_',num2str(AR),...
    '_Vratio_',num2str(volRatio),'.mat'];
sol_all = cell(1,3);
%%%%%%%%  varying xi_s and xi_b  %%%%%%%%%%%%%%%%%%%%%%%%
da = 0.005;
ratio0 = 0;
j = 0;
for ratio = ratio0:da:10
   xi1 = xi10.*ratio;
   xi2 = xi20.*ratio;
    yeq = @(u,y,para)shapef(u,y,para,ka,la,ksig,sigeq,m0,m1,mu,mub,Ga1,Ga2,Sig0,xi1,xi2,Di,a,b,Sp,Vext,Vr);
    ybc = @(ya,yb,para)twobcf(ya,yb,para,ka,ri,vol0);
    opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax);
    sol0 = sol;
    sol = bvp5c(yeq,ybc,sol,opts);
    H = sol.y(4,1)-sol.y(4,end);
    arc = sol.parameters(1);
    [xi10.*ratio,xi20.*ratio,H]
    if abs(sol.parameters(3)) > 10^(-4)
        break
    end
    if sol.stats.maxerr < RTol
        j = j+1;
        sol_all{j,1} = xi10.*ratio;
        sol_all{j,2} = xi20.*ratio;
        sol_all{j,3} = R0;
        sol_all{j,4} = sol;
        sol_all{j,5} = H;
        save(filename,'sol_all')
    end
end


%%%%%%%%%%  varying arclength h  %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
load(filename);
sol = sol_all{j,4};
da = 0.002;
arc0 = sol.parameters(1);
fn0 = sol.parameters(2);
ratio0 = sol_all{j,1}./xi10;
sol.parameters = [fn0;0;ratio0];

for arc = arc0+da:da:4.2489
    yeq = @(u,y,para)shapefA_N(u,y,para,ka,la,ksig,sigeq,m0,m1,mu,mub,Ga1,Ga2,Sig0,xi10,xi20,Di,a,b,Sp,Vext,arc,Vr);
    ybc = @(ya,yb,para)twobcfA(ya,yb,ka,ri,vol0,arc);
    opts = bvpset('RelTol',RTol,'AbsTol',1e-8,'NMax',Nmax);
    sol0 = sol;
    sol = bvp5c(yeq,ybc,sol,opts);
    H = sol.y(4,1)-sol.y(4,end);
    [xi10.*sol.parameters(3),xi20.*sol.parameters(3),arc]

    if abs(sol.parameters(2)) > 10^(-4)
        break
    end

    if sol.stats.maxerr < RTol
        j = j+1;
        sol_all{j,1} = xi10.*sol.parameters(3);
        sol_all{j,2} = xi20.*sol.parameters(3);
        sol_all{j,3} = R0;
        sol_all{j,4} = sol;
        sol_all{j,5} = H;     
        save(filename,'sol_all')
    end
end

%%%%%% Draw the solution branch in parameter space (H-xi_s) %%%%%
figure(1)
xi_scale = ka./Lh;
xi_s = cell2mat(sol_all(:,1));
H = cell2mat(sol_all(:,5));
plot(xi_s./xi_scale,H./Lh,'color','r','LineWidth',3);
box on;
set(gca,'FontName','Times New Roman','FontSize',36,'LineWidth',3.5,'Layer','top');
xlabel('$\tilde{\xi}_s$','FontSize',48,'Interpreter','latex');
ylabel('$\widetilde{H}$','FontSize',48,'Interpreter','latex');
