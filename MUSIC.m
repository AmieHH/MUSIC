function [angle,Pmu] = MUSIC(Wave,pathIndex)
    Wave = squeeze(Wave);
    run("Properties.m");
    Rx = zeros(8,8);
%     pathIndex = 1:20;

    for path = pathIndex
        Rx = Rx + Wave(1:8,path) * Wave(1:8,path)';
    end


    [U,S,V] = svd(Rx);
    targetNum =1;
    En = U(:,targetNum +1:end);
    theta_mat = 0:0.01:pi;
%     theta_mat = -pi/2:0.01:pi/2;
    A = AOA_Phi(theta_mat,fc,c,radius);
    Pmu = 1./ diag(A' * En * En' * A);
    Pmu = abs(Pmu);
    angle = theta_mat(find(Pmu == max(Pmu)));
    %%
%     figure(4)
% hd = plot( theta_mat,Pmu);
% set(hd,'color','r','linewidth',2);
% xlabel('Angle of arrival [rad]');
% ylabel('P');
% set(gca,'FontSize',14);
% axis([-3.2 3.2 0,5]);
% grid on;
% legend("Spatial spectrum");
end