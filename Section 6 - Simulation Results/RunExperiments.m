%% Optionally regenerate the system data
answer = input('Do you want to regenerate the system data? (y/n) [n]: ', 's');

if any(strcmpi(strtrim(answer), {'y', 'yes'}))
    genDir = fullfile(fileparts(mfilename('fullpath')), "..", "GenerateSystemData");

    run(fullfile(genDir, "GenerateSysCell_DuallMassSpring.m"))
    save(fullfile(genDir, "MassSpringSystemData.mat"), "sys_cell_cell", "GapMatCell")

    run(fullfile(genDir, "GenerateSysCell.m"))
    save(fullfile(genDir, "GaussianSystemData.mat"), "sys_cell_cell", "GapMatCell")
end

%%
close all
answer = input('Do you want to save the figures? (y/n) [n]: ', 's');
save_figs = any(strcmpi(strtrim(answer), {'y', 'yes'}));

% V3_PlotFunction("Data\MassSpringSimulationData3.mat", save_figs)
V3_PlotFunction("Data\GaussianSimulationData4.mat", save_figs)