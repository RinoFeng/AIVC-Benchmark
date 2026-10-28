#!/usr/bin/env python3
"""Build review inventories and draft protocol, not training launchers."""
import csv,hashlib,json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
urls={x['model']:x['url'] for x in json.loads((R/'tables/literature_access.json').read_text())}
urls.update(Squidiff_publisher='https://www.nature.com/articles/s41592-025-02877-y',DeepSynergy='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC5925774/fullTextXML',MARSY='https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10359108/fullTextXML',MatchMaker='https://yoksis.bilkent.edu.tr/pdf/files/15293.pdf',CellFlow='https://www.research-collection.ethz.ch/server/api/core/bitstreams/4f42b78a-5f94-4234-a8b7-644864ce7137/content')
rows=[]
for p in sorted((R/'papers').iterdir()):
 if p.suffix not in {'.html','.pdf'}:continue
 rows.append(dict(model=p.stem,url=urls.get(p.stem,''),file=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),review_scope='main_methods_and_combination_experiments; not exhaustive supplement verification'))
with (R/'tables/paper_archive_inventory.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
models=[
('CPA','latent_additive_decoder','PBMC;ComboSciPlex;sciPlex4','P0','source_only','isolated_legacy_env;component_tokens'),
('SAMS_VAE','sparse_latent_additive','Norman;PBMC_adaptation','P0','imported_prior','count_and_condition_adapter'),
('GEARS','genetic_graph','Norman;Wessels','P0','imported_prior','training_only_graph;guide_QC'),
('biolord','learned_expression_additive_for_genetic_pairs','Norman_baseline','P1','imported_prior','not_distribution_generator_in_published_genetic_protocol'),
('scDisInFact','multicondition_disentanglement','PBMC_exploratory','P2','synthetic_smoke_only','independence_assumptions;binary_factors'),
('chemCPA','chemical_structure_latent','ComboSciPlex;sciPlex4','P1','source_only','external_pretraining;chemical_ids'),
('CODEX','intervention_branches','PBMC_adaptation;ComboSciPlex;Norman','P1','source_only','branch_export;proxy_prior'),
('CellFlow','conditional_flow','PBMC;iNeurons;ComboSciPlex','P0','PBMC_3fold_100k_seed42_evaluated','additional_seeds;strong_single_baselines'),
('Squidiff','semantic_shift_diffusion','PBMC_adaptation;Norman;4i','P1','source_only','license_text;dependencies;4i_not_RNA'),
('scDFM','expression_flow_MMD','Norman;ComboSciPlex','P0','source_only','paper_vs_runsh_parameters;gene_graph'),
('scBIG','module_latent_flow','Norman','P1','source_only','external_prior_resources;isolated_JAX'),
('PerturbedVAE','background_response_disentanglement','Norman','P1','source_only','replace_eval_stub;112_vs131_support'),
('AttentionPert','local_global_genetic_attention','Norman;Wessels','P2','source_only','license_unresolved;GO_Gene2Vec'),
('TxPert','multi_graph_genetic','Norman;Wessels','hold','source_only','noncommercial_license_review'),
('PopPert','marginals_copula','single_perturbation_reference','hold_combo','source_only','combination_tokens_not_ready;license'),
('PDGrapher','inverse_target_set_graph','LINCS_target_retrieval','P2','source_only','not_simultaneous_multidrug_scRNA'),
('PHAROS','frozen_model_sequential_search','sciPlex4;ComboSciPlex;later_cytokine','P2','source_only','AB_BA;dose;support_gate;fulltext_access_limited'),
('DeepSynergy','chemical_genomic_MLP','functional_synergy','P2','source_only','separate_endpoint;dedup'),
('MatchMaker','contextual_drug_embeddings','functional_synergy','P2','source_only','leave_pair_out;dedup'),
('MARSY','multitask_synergy','functional_synergy','P2','source_only','LINCS_input;single_response_targets_not_inputs')]
with (R/'tables/model_task_matrix.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['model','mechanism','suggested_tasks','priority','runtime_evidence','blocking_or_caution']);w.writerows(models)
protocol={'status':'DRAFT_NOT_FROZEN_NOT_LAUNCHED','date':'2026-10-12','seeds':[42,43,44],'tasks':['T1_singles_only','T2_combo_holdout','T3_component_holdout','T4_combo_context_holdout','T5_few_shot_separate'],'gene_space':'dataset-specific training-defined common genes; native supplementary','preprocess_fit':'train_only','evaluation_space_fit':'frozen_training_reference_per_fold','training_controls':'declare_inductive_vs_transductive','counts_input':'required_for_count_likelihood_models','expression_eval':'log1p_total10000_primary; normalized_linear_sensitivity','distribution':{'balanced_max_cells_per_group':500,'mmd_subsample':500,'n_sliced_projections':64,'pca':'fixed_for_all_models_in_same_fold','gamma':'fixed_from_training_reference'},'coverage':{'main_min_cells_per_arm':20,'low_coverage_rows':'retain_flag_not_zero','not_a_significance_gate':True},'baselines':['unchanged','training_mean','single_A','single_B','real_single_additive_if_allowed','model_single_additive','training_selected_single','regularized_linear'],'primary_metrics':['pds_cosine','delta_cosine','mse_gain_vs_baseline','signed_recovery_at_100','energy_distance_gain','second_factor_increment_gain','interaction_gain'],'auxiliary_topk':[50,100,200,500],'resource_guards':{'min_free_disk_GiB':150,'download_max_file_GiB':12,'concurrent_training_jobs_initial':1,'max_RAM_GiB':'set_after_live_resource_check; no_whole_dense_default'},'phases':[{'phase':0,'task':'QC_and_freeze_manifests','status':'framework_prepared'},{'phase':1,'task':'PBMC_CPA_CellFlow_multiseed','status':'not_launched'},{'phase':2,'task':'Norman_GEARS_SAMS_scDFM','status':'not_launched'},{'phase':3,'task':'ComboSciPlex_sciPlex4_iNeurons_external_validation','status':'data_preparation_required'},{'phase':4,'task':'target_directed_search','status':'conditional_on_forward_validation'}]}
(R/'configs/benchmark_protocol.json').write_text(json.dumps(protocol,indent=2,ensure_ascii=False)+'\n')
with (R/'configs/example_condition_manifest.csv').open('w',newline='') as f:
 fields=['dataset_id','obs_id','source_experiment','context','components','dose_map','time','split'];w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
 for i,c,s in [(0,[],'train'),(1,['A'],'train'),(2,['B'],'train'),(3,['B','A'],'test')]:w.writerow(dict(dataset_id='SYNTHETIC_EXAMPLE',obs_id=f'cell{i}',source_experiment='not_real_data',context='D1',components=json.dumps(c),dose_map=json.dumps({x:'presence_only' for x in c}),time='24h',split=s))
print('Archived papers:',len(rows),'Model rows:',len(models),'Draft protocol and synthetic example written')
