% setup.m  Add the MWF-MIMOSA MATLAB folders to the path.
% Run once per MATLAB session, from any folder: run('<path to repo>/setup.m')
% The 03_ParamEstimation scripts use relative paths (dict/, utils/), so run
% them from 03_ParamEstimation.

repo_root = fileparts(mfilename('fullpath'));

addpath(genpath(fullfile(repo_root, '02_Recon', 'utils')));                        % recon helpers, mapVBVD2, MEDI toolbox (BET, Fit_ppm_complex_TE)
addpath(genpath(fullfile(repo_root, '03_ParamEstimation', 'utils')));               % signal simulation, dictionary fitting, t2EstiVAPRO
addpath(genpath(fullfile(repo_root, '03_ParamEstimation', 'gacelle-mwf-mimosa')));  % GACELLE MWF fitting

% External tools: uncomment and set to your local installs.
% addpath(genpath('/path/to/pulseq/matlab'));   % https://pulseq.github.io/ (reconstruction reads the .seq file)
% addpath(genpath('/path/to/sepia'));           % https://github.com/kschan0214/sepia (MWF stage: BipolarEddyCorrect)
% home_directory = '/path/to/chi-separation';   % https://github.com/SNU-LIST/chi-separation (used by utils/chi_sep.m)
% addpath(genpath(home_directory));

clear repo_root
