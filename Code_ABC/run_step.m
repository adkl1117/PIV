function run_step(script)
% Run one analysis script in its own workspace, e.g.
%   run_step('A_setup_flow_timing/A4_sampling_rate')
% The steps it depends on must have written their .mat files already (see run_all.m).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'common'));
if ~endsWith(script,'.m'), script = [script '.m']; end
if ~isfile(script), script = fullfile(here,script); end
run(script);
close all;
end
