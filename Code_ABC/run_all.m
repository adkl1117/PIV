% Run the whole cylinder-wake PIV analysis in dependency order (about 2.5 min on a desktop PC).
% Each step runs in its own workspace (run_step), so the scripts' "clear" is harmless.
% Results: <PIV>/Results_ABC/A, /B, /C  (or the folder in the environment variable PIV_RESULTS).
%
% Member A  A_setup_flow_timing           calibration, inflow, Q, u_b, Re, particles, epsilon, sampling rate
% Member B  B_processing_mean_turbulence  vector processing, mean field, Reynolds stresses, TKE
% Member C  C_wake_dynamics_literature    POD, phase averaging, vortices, Tremblay (2001) comparison
% archive/  scripts moved out of the report because of the time limit; not run here (see archive/README.md)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'common'));
steps = { ...
  'A_setup_flow_timing/A1_calibration'                 % images only
  'B_processing_mean_turbulence/B1_process_vectors'    % needs: adopted calibration (piv_cfg)
  'A_setup_flow_timing/A2_inflow_discharge'            % needs: B1
  'B_processing_mean_turbulence/B2_mean_field'         % needs: B1, A2
  'C_wake_dynamics_literature/C1_pod_phase'            % needs: B1
  'C_wake_dynamics_literature/C2_pod_phase_figures'    % needs: C1, A2
  'C_wake_dynamics_literature/C3_wake_dynamics'        % needs: B1, A2, C1
  'A_setup_flow_timing/A3_dissipation_particles'       % needs: B1, A2, C1
  'A_setup_flow_timing/A4_sampling_rate'               % needs: B1, A2, C1, C3
  'A_setup_flow_timing/A5_fs_scenarios'                % needs: B1, A2, C1, C3
  'B_processing_mean_turbulence/B3_figures'            % needs: B1, B2, A2
  'C_wake_dynamics_literature/C4_literature_figures'   % needs: B1, C1, C3
  };
t0 = tic;
for k = 1:numel(steps)
  fprintf('\n========== %s ==========\n', steps{k}); t1 = tic;
  run_step(fullfile(here,[steps{k} '.m']));
  fprintf('---------- %s done in %.0f s\n', steps{k}, toc(t1));
end
fprintf('\nall steps done in %.1f min\n', toc(t0)/60);
