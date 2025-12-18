%% [23 Jul 2025, @Penghui Du]: This code performs community detection using Louvain's algorithm

% - all_subs_fc_parc: parcellated connectivity matrix for community detection
% - n_iter: run [n_iter] iterations to get the optimal result;
% - n_net: the numbers of networks expected
% - rel_path: relative path for saving community detection results
% - parcel_filestem
% - parcels_withmid


save_dir = fullfile(deriv_dir, 'group_mapping', rel_path); 
fprintf('[%s] Performing Community Detection (n_nets = %d)\n', char(datetime), n_nets);
max_round = 5000;  % if it takes > max_round => does not converge
Q = -1e100;
M = [];
gamma = 1;

for i = 1: n_iter

    round_cnt = 0;
    is_converged = false;
    if n_nets == -1
        [curM, curQ] = community_louvain(all_subs_fc_parc, gamma, [], 'negative_asym');
        is_converged = true;
    else
        while true
            [curM, curQ] = community_louvain(all_subs_fc_parc, gamma, [], 'negative_asym');
            % size(unique(curM), 1)
            if size(unique(curM), 1) == n_nets
                is_converged = true;
                break;
            elseif size(unique(curM), 1) < n_nets
                gamma = gamma + 0.05;
            elseif size(unique(curM), 1) > n_nets
                gamma = gamma - 0.05;
            end
            round_cnt = round_cnt + 1;
            if round_cnt > max_round
                warning('Louvian Community Detecton Algorithm Not Converging for %s.', parcel_filestem);
                break;
            end
        end
    end

    if ~is_converged
        continue;
    end
    if curQ > Q
        Q = curQ;
        M = curM;
    end
    if mod(i, ceil(n_iter / 100)) == 0
        fprintf('---- Iter %d, Q = %.4f, gamma = %.2f\n', i, curQ, gamma);
    end

end
fprintf('Best Modularity = %.4f, n_parcels = %d\n', Q, length(unique(M)));
new_labels = int32(zeros(v_hem * 2, 1));
n_parcs = max(unique(parcels_withmid));
for parc_idx = 1: n_parcs
    new_labels(parcels_withmid == parc_idx) = M(parc_idx) + 1;
end
new_labels(parcels_withmid == 0) = 1;

% Create network labels and save results
rsn_labels_cifti = create_cifti(new_labels(~midwall_mask), ...
    'dense', 'both', valid_indices,...
    'labels', [], []...
);
rsn_labels_cifti.diminfo{2}.maps.table(1) = struct('name', 'Boundaries', 'key', 1, 'rgba', [0.667, 0.667, 0.667, 1]');
if size(unique(M)) <= 17
    for net_idx = 1: size(unique(M), 1)
        rsn_labels_cifti.diminfo{2}.maps.table(net_idx + 1) = struct('name', num2str(net_idx, 'Net%d'), 'key', net_idx+1, 'rgba', [rsn_atlas_17_colors(net_idx, :) 1]');
    end
end
cifti_write(rsn_labels_cifti, fullfile(save_dir, [parcel_filestem '_' num2str(threshperc) '.' num2str(n_nets) 'nets.' num2str(n_iter) 'iters.dlabel.nii']));