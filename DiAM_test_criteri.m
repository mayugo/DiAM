%%% Genera estats de tensions aleatoris i els grafica
%%% J.A. Mayugo 2015
clear, close all

%% Dades problema
S_ut = 360; % MPa, resistencia a traccio
S_uc = 780; % MPa, resistencia a compressio
punts = 5000; % nombre d'estats de tensions aleatoris

%% Genera estats plans de tensions aleatoris 
sigma_x  = -S_uc + (S_ut+S_uc).*rand(punts,1);
sigma_y  = -S_uc + (S_ut+S_uc).*rand(punts,1);
sigma_xy = -S_ut + (S_ut+S_ut).*rand(punts,1);

%% Calcula les tensions principals i el coeficient de seguretat
sigma_plot1=[];sigma_plot2=[];sigma_plot3=[];
for i=1:punts
    sigma=sort(eig([sigma_x(i),sigma_xy(i);sigma_xy(i),sigma_y(i)]));
    sigma_A=sigma(2);
    sigma_B=sigma(1);
    SF = f_criteri_MC(S_ut,abs(S_uc),sigma_A,sigma_B); % criteri de falla Coulomb-Mohr
    if (SF>=3)
        sigma_plot3 =[sigma_plot3 sigma];
    elseif (SF>=2)
        sigma_plot2 =[sigma_plot2 sigma];
    elseif (SF>=1)
        sigma_plot1 =[sigma_plot1 sigma];   
    end
end

%% Grafica els punts que el criteri estima que no hi ha rotura
figure; hold on;set(gca,'FontSize',16);
plot(sigma_plot1(2,:),sigma_plot1(1,:),'.b','MarkerSize', 10);
plot(sigma_plot2(2,:),sigma_plot2(1,:),'.m','MarkerSize', 10);
plot(sigma_plot3(2,:),sigma_plot3(1,:),'.g','MarkerSize', 10);
xlabel('$\sigma_A$ [MPa]','Interpreter','latex','FontSize',18);
ylabel('$\sigma_B$ [MPa]','Interpreter','latex','FontSize',18);
legend('$1 \leq SF < 2$','$2 \leq SF < 3$','$SF \geq 3$','Interpreter','latex',...
       'FontSize',18,'Location','NorthWest');
exportgraphics(gcf,'./figures/DiAM_test_criteria.pdf','ContentType','vector');
