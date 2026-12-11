import numpy as np
from scipy.stats import nbinom

def run_sv_simulation(df, target_col, expected_col, alpha=0.5, n_spikes=200):
    print(f"\n====  (SV) : {target_col} ====")
    #  1: “”
    # (>1)，，
    cold_mask = (df[target_col] <= df[expected_col]) & (df[expected_col] >= 2)
    candidate_indices = df[cold_mask].index.tolist()
    #  2:  (Fold Change = 2.5, 3.0, 4.0)
    fold_changes = [2.0, 2.5, 3.0, 4.0, 5.0]
    results = []
    for fc in fold_changes:
        df_sim = df.copy()
        #  n_spikes 
        np.random.seed(42) # ，
        spiked_idx = np.random.choice(candidate_indices, size=n_spikes, replace=False)
        #  3: ！
        # 
        target_means = df_sim.loc[spiked_idx, expected_col] * fc
        #  ()
        df_sim['sim_ac'] = df_sim[target_col] 
        #  200  SV
        df_sim.loc[spiked_idx, 'sim_ac'] = np.random.poisson(target_means)
        #  4:  —— 
        n_param = 1 / alpha
        p_param = n_param / (n_param + df_sim[expected_col])
        p_vals = nbinom.sf(df_sim['sim_ac'] - 1, n_param, p_param)
        oe_ratios = df_sim['sim_ac'] / df_sim[expected_col]
        # 
        called_mask = (p_vals < 0.01) & (oe_ratios > 2.0) & (df_sim['sim_ac'] > 5)
        called_idx = set(df_sim[called_mask].index)
        spiked_set = set(spiked_idx)
        #  5: 
        tp = len(spiked_set.intersection(called_idx)) #  (True Positive)
        recall = tp / n_spikes # 
        print(f": {fc:.1f}x  | : {tp}/{n_spikes} | Recall: {recall:.1%}")
        results.append({'Fold_Change': fc, 'Recall': recall})
    return pd.DataFrame(results)

#  DEL 
sim_results_del = run_sv_simulation(merged_df, 'sv_del_ac_sum', 'DEL_expected', alpha=0.5, n_spikes=200)

#  INS 
sim_results_ins = run_sv_simulation(merged_df, 'sv_ins_ac_sum', 'INS_expected', alpha=0.5, n_spikes=200)