% clc;
% clear;
% load('./data/Shape_SteadyState_ChangeShell_ka_0.2_R0_1.18_mu_1_mub_0_Ga1_0_Ga2_4_Aspect_1.5.mat');
for i = 1:1:size(sol_all,1)
    the = 0:0.01:pi;
    sol = sol_all{i,4};
    r = sol.y(3,:);
    z = sol.y(4,:);
    a = sol_all{i,1};
    b = sol_all{i,2};
    epsilon = sol_all{i,5};
    plot(r,z,'color','r');
    hold on
    plot(-r,z,'color','r');
    hold on;
    plot(b*sin(the),a*cos(the),'color','k','LineWidth',2);
    plot(-b*sin(the),a*cos(the),'color','k','LineWidth',2);
    axis equal;
    hold off;
    title({['epsilon = ',num2str(epsilon,'%.3f')]});
    set(gcf, 'outerposition', get(0,'ScreenSize'));
    pause(0.01);
end