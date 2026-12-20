function folders = check_fig5(folders)
%CHECK_FIG5 Optional end-to-end regression for the two published example cells.
%   setup; folders = check_fig5();       % Runs four full MATLAB trials.
%   check_fig5(folders);                 % Checks existing results in that order.
% The reference contains all 110 LGN trains and all 986 ROI spike trains.
% Exact replay assumes the MATLAB twister and compatible floating point.
presets = {'disordered_lgn','disordered_lgn','low_lgn','low_lgn'};
conditions = {'grating','onset','grating','onset'};
duration = [3 2.5 4 2.5];
onset = [0 1.5 0 1.5];
seeds = [1291022201 1291022801 1273000201 1273000601];
% SHA-256 of the archived trial counts and 0.1 ms event ticks in cell order.
lgn_ref = {
    'd0f5d2863ff28ebb274f6d5b231fbf355a6537e0b59e00e34c8941c8c29c1c6c'
    '938d0ab2f95b80a4f45986d6cc0185eb30bca95b2176393f056e07b93123d4e4'
    'dab24a82221fafc4455da4ef9a91f438d602b0f023680da3f6b35c998f37007f'
    '8b25417dd9972b8cb587ea278a3d56321dd5330e6170db65689817c53e5018ad'};
roi_ref = {
    '6cd8ec9aa161ab801722981993a1300a7f3f5d6f9d15d036f488dc2db6d7c71d'
    'ed3f1cfcba834551ef7c7e24b20fcd4d50b23a93eb3a6e99106a2a4dfb5ad361'
    '3f4db7b2150627a9a75256b3d2428edfdf7724e49243205fe1b3669a9e417282'
    '3baa6e46fb2ad548b380147d16033e09423d97f27ec4911b3de0886076cca968'};
if nargin==0, folders=cell(1,4); end
assert(iscell(folders) && numel(folders)==4);
for i=1:4
    cfg = model_config(presets{i});
    cfg.condition = conditions{i};
    cfg.lgn_seed = seeds(i);
    cfg.duration_s = duration(i);
    cfg.onset_s = onset(i);
    cfg.analysis_start_s = max(1,onset(i));
    if isempty(folders{i}), folders{i}=run_simulation(cfg); end
    r = load(fullfile(folders{i},'result.mat'),'cfg','lgn','spike','roi_e','roi_i','random_state');
    assert(isequal(r.cfg,cfg), 'Unexpected configuration in %s.', folders{i});
    assert(isequal(r.random_state.lgn_after,r.random_state.v1_before));
    roi = r.spike(:,[r.roi_e r.roi_i]);
    assert(strcmp(spike_hash(r.lgn.',10),lgn_ref{i}), 'LGN mismatch for seed %d.', seeds(i));
    assert(strcmp(spike_hash(roi,1e4),roi_ref{i}), 'ROI mismatch for seed %d.', seeds(i));
    fprintf('%s %s: %d LGN and %d ROI spikes matched.\n', ...
        cfg.preset,cfg.condition,sum(r.lgn(:,1)),sum(roi(1,:)));
end
end

function hex = spike_hash(spikes,ticks_per_unit)
counts = spikes(1,:);
times = spikes(2:end,:);
events = times((1:size(times,1))' <= counts);
hex = array_hash(uint32([counts(:); round(events*ticks_per_unit)]));
end
