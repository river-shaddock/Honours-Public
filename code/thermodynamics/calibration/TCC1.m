%% TCC1 Calibration


%% Import data

tcd = readmatrix("/Users/rivershaddock/Honours/data/sensors/2025-05-05T15-56-44_log.csv");
tct = array2table(tcd(:,[1,4:11]),VariableNames= ...
    {'T','TC1','TC2','TC3','TC4','TC5','TC6','TC7','TC8'});
tct.T = seconds(tct.T);


%% Average
m = mean(tct);
reference = 8.706;

offset = m - reference;
disp(offset)
