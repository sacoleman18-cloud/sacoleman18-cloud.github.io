parameter	median	lower_95	upper_95
rho_v2	1.559539799	1.181414872	1.923800346
exp_rho_v2	4.757003544	3.264385758	6.836920425
mu_v2	-13.76506629	-14.06577869	-13.48842903
sigma_shared_v2	1.341769936	1.195694784	1.509887311
range_shared_m_v2	760.113797	623.8909157	934.0538175
sigma_delta_v2	0.895358659	0.635533352	1.235024081
range_delta_m_v2	1688.02221	971.6441302	3050.458851


metric	value
city_area_m2	88966300.94
area_weighted_global_delta_mean	0.086122124
area_weighted_global_delta_median	0.074681089
area_weighted_global_delta_lower_95	-0.215508273
area_weighted_global_delta_upper_95	0.469258578
area_weighted_mean_of_pointwise_delta_means	0.087149408
area_weighted_mean_of_pointwise_lower_95	-1.37492341
area_weighted_mean_of_pointwise_upper_95	1.55569465
city_area_credibly_male_biased_vs_baseline_percent	0.372051474
city_area_credibly_female_biased_vs_baseline_percent	0.161127242
observed_male_events	777
fitted_male_events	1103.619076
fitted_male_percent_of_observed	142.0359172
observed_female_events	146
fitted_female_events	211.7503267
fitted_female_percent_of_observed	145.0344703
observed_male_female_ratio	5.321917808
posterior_median_exp_rho_v2	4.757002275

model	description	waic	dic	runtime_seconds	delta_dic_vs_best	delta_waic_vs_best
M0	No sex difference (shared field only)	91505.82442	16101.04083	75.64	705.9839786	12274.06338
M1	Constant sex ratio (rho), no spatial delta	83848.03807	15821.55607	106.75	426.4992269	4616.277035
M2	Full marked LGCP (rho + delta)	79231.76104	15395.05685	736.25	0	0

sex	cells	observed_total	fitted_total	spearman
Female	316	146	212.8134908	0.619647517
Male	316	777	1103.040234	0.81861627

scenario	delta_mean_correlation_with_baseline
tight	0.999716252
loose	0.999556464

scenario	parameter	median	lower_95	upper_95
baseline	exp_rho	4.757002275	3.264380908	6.836926932
baseline	sigma_shared	1.341769046	1.195695235	1.509887382
baseline	range_shared_m	760.1138285	623.8916702	934.0541388
baseline	sigma_delta	0.895360365	0.635533121	1.235027784
baseline	range_delta_m	1688.026136	971.6362228	3050.440868
baseline	dic	15395.05685	NA	NA
tight	exp_rho	4.754965365	3.332098574	6.706547884
tight	sigma_shared	1.333507074	1.190046133	1.498383392
tight	range_shared_m	752.0707353	617.8533442	922.7657404
tight	sigma_delta	0.858149905	0.610253636	1.179308615
tight	range_delta_m	1605.095463	928.1600612	2866.492781
tight	dic	15393.85285	NA	NA
loose	exp_rho	4.764305074	3.198239783	6.98048025
loose	sigma_shared	1.352341503	1.203189995	1.524358121
loose	range_shared_m	772.2601385	633.5565977	949.449097
loose	sigma_delta	0.922613181	0.65302787	1.283801409
loose	range_delta_m	1804.92367	1042.689787	3316.619398
loose	dic	15387.50905	NA	NA


