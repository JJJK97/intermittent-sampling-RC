clear; close all; clc
CM = default_CM();

%% 
intermittent = load('Intermittent_RC\Intermittent_RC.mat');
classic = load('Classic RC\classic_RC.mat');

%% 
fig = figure; hold on; grid on; box on;
xlabel('Sample number [-]');
ylabel('Error [$\mu$m]');
plot(1*classic.e_mat(:,25)*1e6, 'Color',CM(:,7),  'LineWidth',1.5);
plot(1*intermittent.e_mat(:,25)*1e6, 'Color',CM(:,5), 'LineWidth',1.5);

%
% figure; hold on; grid on;
% xlabel('Time [s]')
% ylabel('$||e||_{\textnormal{RMS}}$ [$\mu$m]')
% plot(classic.t, classic.e_mat,'Color',CM(:,7))


%%
ax = gca;
ax.YLim = [-8000, 8000];
ax.FontSize = 16;
width = 9.2;
height=  4.5;
fig.Units = 'centimeters';
fig.Position = [fig.Position(1), height, fig.Position(3), width];

tightfig(fig);
save2pdf('Error_converged_simulation.pdf', fig, 500);

%%
figure; hold on; grid on;
plot(vecnorm(intermittent.e_mat))
plot(vecnorm(classic.e_mat))
xlabel('Iteration');
ylabel('Error norm')