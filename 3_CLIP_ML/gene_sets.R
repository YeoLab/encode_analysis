library(ggbeeswarm)
library(tidyverse)
go_data = bind_rows(
	read_tsv("output/gene_sets/EIF2B5.enriched_terms.tsv.gz") %>% mutate(RBP = "EIF2B5"),
	read_tsv("output/gene_sets/EIF2D.enriched_terms.tsv.gz") %>% mutate(RBP = "EIF2D"),
	read_tsv("output/gene_sets/EIF2S2.enriched_terms.tsv.gz") %>% mutate(RBP = "EIF2S2"),
	read_tsv("output/gene_sets/EIF3J.enriched_terms.tsv.gz") %>% mutate(RBP = "EIF3J"),
	read_tsv("output/gene_sets/RPL29.enriched_terms.tsv.gz") %>% mutate(RBP = "RPL29"),
	read_tsv("output/gene_sets/RPL35A.enriched_terms.tsv.gz") %>% mutate(RBP = "RPL35A"),
	read_tsv("output/gene_sets/RPS14.enriched_terms.tsv.gz") %>% mutate(RBP = "RPS14"),
	read_tsv("output/gene_sets/RPS19.enriched_terms.tsv.gz") %>% mutate(RBP = "RPS19"),
	read_tsv("output/gene_sets/RPS3A.enriched_terms.tsv.gz") %>% mutate(RBP = "RPS3A")
	)

top_terms = go_data %>% group_by(RBP) %>% mutate(category = substr(term, 1, 4), word = substr(term, 6, nchar(term))) %>%
	group_by(RBP, category) %>% arrange(p_unadjusted) %>% filter(l2fc > 0) %>% filter(p_adj < 0.05, row_number() <=1) %>% pull(term) %>% unique

pdf("figures/translation_go_bars.pdf",height = 2.6, width = 4)
go_data %>% group_by(RBP) %>% mutate(category = substr(term, 1, 4), word = tolower(substr(term, 6, nchar(term))) %>% gsub("_", " ",.)) %>%
	group_by(RBP, category) %>% arrange(p_unadjusted) %>% filter(l2fc > 0) %>% filter(p_adj < 0.05, term %in% top_terms) %>% 
		mutate(word = factor(word, levels = unique(word)), RBP = factor(RBP, levels = c("EIF3J","EIF2S2","EIF2D","EIF2B5","RPL29","RPL35A","RPS3A","RPS19","RPS14"))) %>%
	ggplot(aes(x=RBP,y=word,fill = l2fc, label = paste0(n_genes_enriched, "/", n_genes_term))) + theme_bw(base_size = 7) + 
	theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), axis.text.x = element_text(angle = 90),legend.position = "top",strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white")) +
	geom_tile() +  scale_y_discrete(position = "right") +
	xlab("") + ylab("Term") + 
	scale_fill_viridis("Enrichment log2", option="B",end = 0.92) + facet_grid(category~., space = "free_y", scales="free_y",switch="y")
dev.off()
# + geom_text(size = 2, color = "white", hjust = 1.1)
# , plot.margin=margin(5,5,5,0)

samba_colors = c("#1B85ED", "#1AA2F6", "#00BFFF", "#4AC596", "#00CC00", "#A7D400", "#FFD700", "#FFBE00", "#FFA500", "#636363")
scl = read_tsv("subcellular_location.tsv") %>% mutate(RBP=`Gene name`)
tsne_data = read_tsv("output/tsne/skipper.tsne_query.tsv")

c_data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% inner_join(.,scl) %>% rowwise %>%
mutate(localization = ifelse(is.na(`Main location`), "No data", ifelse(grepl("Cytosol", paste0(`Main location`, `Additional location`)), "Cytosol", "Elsewhere"))) %>% ungroup 
pdf(paste0("figures/subcellular.tsne_query.cytosol.pdf"),height = 1, width = 2.3)
ggplot(c_data,aes(tsne_1, tsne_2,color = localization)) + theme_bw(base_size = 7) + 
	geom_point(size = 0.8,stroke=0) + theme(panel.grid = element_blank(),aspect.ratio = 1,legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm")) + 
	xlab("t-SNE 1") + ylab("t-SNE 2") + 
	scale_color_manual(values = c(samba_colors[2],"#d9d9d9", "#bdbdbd")) +
	scale_fill_manual(values = c(samba_colors[2],"#d9d9d9", "#bdbdbd")) +
	geom_point(data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% anti_join(.,scl),shape = 21, fill = NA, color = "#d9d9d9",size = 0.5,stroke = 0.3)+
	geom_point(data = c_data %>% filter(class =="Query"), shape = 21, aes(fill = localization), color = "#636363",size = 0.5,stroke = 0.3)	
	# geom_text_repel(data=tsne_data %>% filter(class == "Query"), aes(label = id), color="black", size = 1.4,min.segment.length = 0.1,segment.size = 0.2)
dev.off() 

nl_data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% inner_join(.,scl) %>% rowwise %>%
mutate(localization = ifelse(is.na(`Main location`), "No data", ifelse(grepl("Nucleoli", paste0(`Main location`, `Additional location`)), "Nucleoli", "Elsewhere"))) %>% ungroup %>%
mutate(localization = factor(localization,levels = c("Nucleoli","Elsewhere"))) 
pdf(paste0("figures/subcellular.tsne_query.nucleoli.pdf"),height = 1, width = 2.3)
ggplot(nl_data, aes(tsne_1, tsne_2,color = localization)) + theme_bw(base_size = 7) + 
	geom_point(size = 0.8,stroke=0) + theme(panel.grid = element_blank(),aspect.ratio = 1,legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm")) + 
	xlab("t-SNE 1") + ylab("t-SNE 2") + 
	scale_color_manual(values = c(samba_colors[8],"#d9d9d9", "#bdbdbd")) +
	scale_fill_manual(values = c(samba_colors[8],"#d9d9d9", "#bdbdbd")) +
	geom_point(data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% anti_join(.,scl),shape = 21, fill = NA, color = "#d9d9d9",size = 0.5,stroke = 0.3)+
	geom_point(data = nl_data %>% filter(class =="Query"), shape = 21, aes(fill = localization), color = "#636363",size = 0.5,stroke = 0.3)	
	# geom_text_repel(data=tsne_data %>% filter(class == "Query"), aes(label = id), color="black", size = 1.4,min.segment.length = 0.1,segment.size = 0.2)
dev.off() 
np_data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% inner_join(.,scl) %>% rowwise %>%
mutate(localization = ifelse(is.na(`Main location`), "No data", ifelse(grepl("Nucleoplasm", paste0(`Main location`, `Additional location`)), "Nucleoplasm", "Elsewhere"))) %>% ungroup %>%
mutate(localization = factor(localization,levels = c("Nucleoplasm","Elsewhere"))) 
pdf(paste0("figures/subcellular.tsne_query.nucleoplasm.pdf"),height = 1, width = 2.3)
ggplot(np_data, aes(tsne_1, tsne_2,color = localization)) + theme_bw(base_size = 7) + 
	geom_point(size = 0.8,stroke=0) + theme(panel.grid = element_blank(),aspect.ratio = 1,legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm")) + 
	xlab("t-SNE 1") + ylab("t-SNE 2") + 
	scale_color_manual(values = c(samba_colors[5],"#d9d9d9", "#bdbdbd")) +
	scale_fill_manual(values = c(samba_colors[5],"#d9d9d9", "#bdbdbd")) +
	geom_point(data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% anti_join(.,scl),shape = 21, fill = NA, color = "#d9d9d9",size = 0.5,stroke = 0.3)+
	geom_point(data = np_data %>% filter(class =="Query"), shape = 21, aes(fill = localization), color = "#636363",size = 0.5,stroke = 0.3)	
	# geom_text_repel(data=tsne_data %>% filter(class == "Query"), aes(label = id), color="black", size = 1.4,min.segment.length = 0.1,segment.size = 0.2)
dev.off() 
mt_data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% inner_join(.,scl) %>% rowwise %>%
mutate(localization = ifelse(is.na(`Main location`), "No data", ifelse(grepl("Mitochondria", paste0(`Main location`, `Additional location`)), "Mitochondria", "Elsewhere"))) %>% ungroup %>%
mutate(localization = factor(localization,levels = c("Mitochondria","Elsewhere"))) 
pdf(paste0("figures/subcellular.tsne_query.mitochrondria.pdf"),height = 1, width = 2.3)
ggplot(mt_data %>% filter(class !="Query"), aes(tsne_1, tsne_2,color = localization)) + theme_bw(base_size = 7) + 
	geom_point(size = 0.8,stroke=0) + theme(panel.grid = element_blank(),aspect.ratio = 1,legend.key.size = unit(0.25,"cm"), legend.spacing.y = unit(0.2,"cm")) + 
	xlab("t-SNE 1") + ylab("t-SNE 2") + 
	scale_color_manual(values = c(samba_colors[6],"#d9d9d9", "#bdbdbd")) +
	scale_fill_manual(values = c(samba_colors[6],"#d9d9d9", "#bdbdbd"),drop=FALSE) +
	geom_point(data = tsne_data %>% rename(RBP=rbp) %>% mutate(RBP= ifelse(class == "Query", id, RBP)) %>% anti_join(.,scl),shape = 21, fill = NA, color = "#d9d9d9",size = 0.5,stroke = 0.3)+
	geom_point(data = mt_data %>% filter(class =="Query"), shape = 21, aes(fill = localization), color = "#636363",size = 0.5,stroke = 0.3)
	# geom_text_repel(data=tsne_data %>% filter(class == "Query"), aes(label = id), color="black", size = 1.4,min.segment.length = 0.1,segment.size = 0.2)
dev.off() 


translation_windows = bind_rows(
	read_tsv("output/reproducible_enriched_windows/EIF2B5.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "EIF2B5_K562"),
	read_tsv("output/reproducible_enriched_windows/EIF2D.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "EIF2D_K562"),
	read_tsv("output/reproducible_enriched_windows/EIF2S2.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "EIF2S2_K562"),
	read_tsv("output/reproducible_enriched_windows/EIF3J.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "EIF3J_K562"),
	read_tsv("output/reproducible_enriched_windows/RPL29.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "RPL29_K562"),
	read_tsv("output/reproducible_enriched_windows/RPL35A.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "RPL35A_K562"),
	read_tsv("output/reproducible_enriched_windows/RPS14.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "RPS14_K562"),
	read_tsv("output/reproducible_enriched_windows/RPS19.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "RPS19_K562"),
	read_tsv("output/reproducible_enriched_windows/RPS3A.reproducible_enriched_windows.tsv.gz") %>% mutate(id = "RPS3A_K562")
	)

translation_windows %>% transmute(query=id,name,query_e = enrichment_l2or_mean) %>% group_by(query) %>% mutate(n_windows_query = n()) %>% ungroup %>% inner_join(encode_windows %>% group_by(id) %>% mutate(n_windows_encode = n()) %>% ungroup) %>% group_by(query,id,n_windows_query,n_windows_encode) %>% count(name = "intersection") %>% mutate(J = intersection/(n_windows_query + n_windows_encode - intersection)) %>% arrange(J %>% desc)  
translation_windows %>% transmute(query=id,name,query_e = enrichment_l2or_mean) %>% group_by(query) %>% mutate(n_windows_query = n()) %>% ungroup %>% inner_join(encode_windows %>% group_by(id) %>% mutate(n_windows_encode = n()) %>% ungroup) %>% group_by(query,id,n_windows_query,n_windows_encode) %>% filter(n() >= 50) %>% summarize(cor = cor(query_e, enrichment_l2or_mean,m="s")) %>% arrange(cor %>% desc) %>% head(20)

# MAN1B1 where there is ton of RPS19 binding
# chr9
# 137101772
# 137105924
bedtools intersect -wo -s -a output/finemapping/mapped_sites/EIF2B5.finemapped_windows.bed.gz -b  <(zcat output/reproducible_enriched_windows/EIF2B5.reproducible_enriched_windows.tsv.gz | awk 'NR != 1') | cut -f 4,21-29 | awk 'BEGIN {print "name\tfeature_type_top\tfeature_types\tgene_name\tgene_id\ttranscript_id\tgene_type_top\tgene_types\ttranscript_type_top\ttranscript_types"} {print}' > ~/y3/encode/pipeline/function/mw_annotations/EIF2B5.tsv
# RPS19_mw = read_tsv("mw_annotations/RPS19.tsv")
mw = read_tsv("mw_annotations/EIF2B5.tsv")
ref %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw) %>% mutate(delta = scale(mut_score- seq_score)) %>% filter(ac > 0) %>% group_by(gene_name,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% summarize(delta = mean(delta),n=n()) %>% group_by(gene_name) %>% filter(n() ==4, min(n) >=10) %>% mutate(dd=(max(delta) - min(delta))) %>% arrange(desc(dd))

# permuted_freq_data = lapply(seq(1000), function(i)
# 	ref %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw)%>% mutate(delta = mut_score- seq_score) %>% filter(ac > 0)  %>% transmute(gene_name,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare"))),delta)  %>% group_by(freq) %>% mutate(sample_name = sample(gene_name)) %>% group_by(sample_name) %>% filter(sum(freq=="common") >=15) %>%  summarize(ddelta = mean(delta[freq=="common"]) - mean(delta[freq=="singleton"]), n=n()) %>% filter(!is.na(ddelta)) 
# 	) %>% bind_rows
# ref %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw)%>% mutate(delta = mut_score- seq_score) %>% filter(ac > 0)  %>% distinct(chr,pos,strand,alt,gene_name,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare"))),delta) %>% group_by(gene_name) %>% filter(sum(freq=="common") >=5) %>% summarize(ddelta = mean(delta[freq=="common"] - delta[freq=="singleton"])) %>% filter(!is.na(ddelta)) %>% mutate(p = pmax(1 - permuted_dist(ddelta), 0.5 / nrow(permuted_freq_data))) %>% mutate(q = p.adjust(p,"fdr")) %>% arrange(p)
# permuted_dist = ecdf(permuted_freq_data$ddelta)

permuted_lm_data = lapply(seq(5000), function(i)
# permuted_lm_data = lapply(seq(100), function(i)
	ref %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw) %>% mutate(delta = mut_score- seq_score) %>% filter(ac > 0)  %>% transmute(gene_name,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare"))),delta)  %>% group_by(freq) %>% mutate(sample_name = sample(gene_name)) %>% group_by(sample_name) %>% mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common")) %>% as.numeric) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2]) 
	) %>% bind_rows
ecdf_data = permuted_lm_data %>% filter(!is.na(beta)) %>% group_by(sample_name) %>% do(ecdf = ecdf(.$beta))
var_data = ref %>% inner_join(mut) %>% inner_join(seq) %>% inner_join(mw)%>% mutate(delta = mut_score- seq_score) %>% filter(ac > 0)  %>% distinct(chr,pos,strand,alt,gene_name,rbp,freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare"))),delta) %>% mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common")))
# write_tsv(var_data, "gnomad/data/EIF2B5.var_data.tsv")
# write_tsv(permuted_lm_data, "gnomad/data/EIF2B5.permuted_data.tsv")
beta_data = var_data %>% group_by(rbp,gene_name) %>% mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common")) %>% as.numeric) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2],intercept = lm(delta ~ freq) %>% coef %>% .[1]) %>% arrange(beta %>% desc)
var_data %>% filter(rbp %in% c("RPS19","EIF2B5"), gene_name %in% c("MAN1B1","LAMP1","RPL5","GRSF1")) %>% group_by(rbp,gene_name) %>% count

#   rbp    gene_name     n
# 1 EIF2B5 GRSF1        90
# 2 EIF2B5 LAMP1        47
# 3 EIF2B5 MAN1B1       46
# 4 EIF2B5 RPL5        147
# 5 RPS19  LAMP1       244
# 6 RPS19  MAN1B1      609
pdf("figures/RPS19.MAN1B1_LAMP1.gnomad.slope.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(rbp == "RPS19",gene_name %in% c("MAN1B1","LAMP1")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
coord_cartesian(ylim=c(-0.5, 0.25))+
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_abline(data = filter(beta_data, rbp == "RPS19", gene_name %in% c("MAN1B1","LAMP1")), color = "#d9d9d9", aes(slope=beta, intercept=intercept),size = 1.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) +
geom_point(data = var_data %>% filter(rbp == "RPS19") %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Change in predicted binding") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

pdf("figures/EIF2B5.RPL5_GRSF1.gnomad.slope.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(rbp == "EIF2B5",gene_name %in% c("RPL5","GRSF1")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
coord_cartesian(ylim=c(-0.75, 0.25))+
geom_abline(data = filter(beta_data, rbp == "EIF2B5", gene_name %in% c("RPL5","GRSF1")), color = "#d9d9d9", aes(slope=beta, intercept=intercept),size = 1.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% filter(rbp == "EIF2B5") %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()


pdf("figures/RPS19.MAN1B1_LAMP1.gnomad.points.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(rbp == "RPS19",gene_name %in% c("MAN1B1","LAMP1")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_quasirandom(stroke=0,size=0.8,color = "#d9d9d9") +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Variant delta score") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()


pdf("figures/RPS19.MAN1B1_LAMP1.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("MAN1B1","LAMP1")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Change in predicted binding") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

pdf("figures/RPL35A.H2AC13_TRIM27.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("H2AC13","TRIM27")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

pdf("figures/RPL29.RNGTT_TRIM52.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("RNGTT","TRIM52")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

pdf("figures/EIF3J.NSD2_PDIA4.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("NSD2","PDIA4")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

pdf("figures/EIF2B5.RPL5_GRSF1.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("RPL5","GRSF1")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()
pdf("figures/EIF2B5.GABPB1_AS1_CHASERR.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("GABPB1-AS1","CHASERR")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()
pdf("figures/EIF2B5.GABPB1_AS1_CHASERR.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("GABPB1-AS1","CHASERR")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

pdf("figures/UPF1.DDX6_PRKCA.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% c("DDX6","PRKCA")),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) + scale_x_discrete(drop=FALSE) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()


# pdf("figures/RPS19.LAMP1.gnomad.pdf",height = 1.3, width = 2.2)
# ggplot(var_data %>% filter(gene_name=="LAMP1"),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
# scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~gene_name) +
# # geom_quasirandom(color = "#d9d9d9",size = 0.5) +
# geom_hline(yintercept = 0) +
# geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) +
# xlab("Variant bin") + ylab("Change in predicted binding") +
# theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
# dev.off()

var_data %>% mutate(freq=factor(freq, levels = c("singleton","very rare","rare","common"))) %>% group_by(gene_name) %>% mutate(freq = as.numeric(freq)) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2])  %>% inner_join(ecdf_data %>% rename(gene_name = sample_name)) %>% rowwise %>% mutate(p = pmax(1 - ecdf(beta),1/10000)) %>% ungroup %>% mutate(q = p.adjust(p,"fdr")) %>% arrange(p)

# RPS19
#    gene_name       beta ecdf          p      q
#    <chr>          <dbl> <list>    <dbl>  <dbl>
#  1 LAMP1         0.0578 <ecdf> 0.0001   0.0138
#  2 MAN1B1        0.0404 <ecdf> 0.0001   0.0138
#  3 RP11-480A16.2 0.0421 <ecdf> 0.0001   0.0138
#  4 PDCD6         0.0354 <ecdf> 0.000200 0.0166
#  5 RP11-43F13.1  0.0414 <ecdf> 0.000200 0.0166
#  6 MAD1L1        0.0348 <ecdf> 0.002    0.138 
#  7 CCDC66        0.0567 <ecdf> 0.0066   0.355 
#  8 RPAP3         0.0840 <ecdf> 0.00720  0.355 
#  9 FBXL4         0.102  <ecdf> 0.0078   0.355 
# 10 C1GALT1       0.0435 <ecdf> 0.0088   0.355 
# 11 RP11-719N9.1  0.0358 <ecdf> 0.00940  0.355 
# 12 LNPK          0.0978 <ecdf> 0.0136   0.447 
# 13 PDS5B         0.138  <ecdf> 0.014    0.447 
# 14 PRRC2C        0.0971 <ecdf> 0.017    0.504 
# 15 SMYD3         0.0296 <ecdf> 0.0222   0.586 
# 16 CTD-2134P3.1  0.0959 <ecdf> 0.0226   0.586 
# 17 CDKAL1        0.119  <ecdf> 0.0284   0.693 
# 18 UGGT2         0.0733 <ecdf> 0.0318   0.716 
# 19 SLC30A7       0.0607 <ecdf> 0.0328   0.716 
# 20 ZNF93         0.117  <ecdf> 0.0352   0.730

# RPL35A
# gene_name                                         beta ecdf         p      q
#    <chr>                                            <dbl> <list>   <dbl>  <dbl>
#  1 H2AC13                                          0.0327 <ecdf> 0.0001  0.0168
#  2 H2BC11                                          0.0400 <ecdf> 0.0001  0.0168
#  3 H2BC19P                                         0.133  <ecdf> 0.0001  0.0168
#  4 H2BC7                                           0.0462 <ecdf> 0.0001  0.0168
#  5 RP11-160E2.6:SNORD3D                            0.0255 <ecdf> 0.0001  0.0168
#  6 RP11-736I24.5:RP11-736I24.3:RP5-1086D14.6:Y_RNA 0.0536 <ecdf> 0.0001  0.0168
#  7 TRIM27                                          0.0221 <ecdf> 0.0008  0.115 
#  8 LSM2                                            0.0597 <ecdf> 0.001   0.126 
#  9 RNY3                                            0.0369 <ecdf> 0.0026  0.291 
# 10 RPL36                                           0.0256 <ecdf> 0.004   0.404 
# 11 ZNF512B                                         0.0659 <ecdf> 0.0048  0.440 
# 12 HSPB1                                           0.0171 <ecdf> 0.00540 0.454 
# 13 H2AC4                                           0.0303 <ecdf> 0.00920 0.714 
# 14 RPS29                                           0.0322 <ecdf> 0.01    0.721 
# 15 H3C13                                           0.0186 <ecdf> 0.0134  0.841 
# 16 CTD-2651B20.6                                   0.0307 <ecdf> 0.0142  0.841 
# 17 SEPT5-GP1BB:SEPTIN5:GP1BB                       0.0246 <ecdf> 0.0148  0.841 
# 18 PABPC1                                          0.0237 <ecdf> 0.015   0.841 
# 19 H2BC15                                          0.0321 <ecdf> 0.0162  0.848 
# 20 H2AC11                                          0.0234 <ecdf> 0.0168  0.848

go = fgsea::gmtPathways("~/y3/encode/pipeline/06_20220816/tools/c5.go.v7.5.1.symbols.gmt")
go[["GOCC_DNA_PACKAGING_COMPLEX"]]

pdf("figures/RPL35A.GOCC_DNA_PACKAGING_COMPLEX.gnomad.pdf",height = 1.5, width = 3.4)
ggplot(var_data %>% filter(gene_name %in% go[["GOCC_DNA_PACKAGING_COMPLEX"]]) %>% mutate(set ="DNA packaging"),aes(freq, delta, color = freq)) + theme_bw(base_size = 7) +
scale_color_manual(values = samba_colors[c(2,4,6,8)]) + facet_wrap(~set) +
# geom_quasirandom(color = "#d9d9d9",size = 0.5) +
geom_hline(yintercept = 0) +
geom_boxplot(size = 0.5,outlier.shape =NA,fill=NA) +
geom_point(data = var_data %>% group_by(freq) %>% summarize(delta = mean(delta)), color = "#636363",group=1,stroke=0,shape=18,size=1.3) +
xlab("Variant bin") + ylab("Prediced variant effect") +
theme(aspect.ratio = 1, strip.background = element_rect(fill = "#636363"), strip.text = element_text(color = "white"), panel.grid = element_blank(),axis.text.x = element_text(angle = 30,hjust=1))
dev.off()

# EIF2D
#    gene_name   beta ecdf         p      q
#    <chr>      <dbl> <list>   <dbl>  <dbl>
#  1 F11-AS1   0.0319 <ecdf> 0.0001  0.0298
#  2 VHL       0.0314 <ecdf> 0.00333 0.497 
#  3 TMEM123   0.0442 <ecdf> 0.0133  0.930 
#  4 FUBP3     0.0448 <ecdf> 0.02    0.930 
#  5 MORF4L2   0.0275 <ecdf> 0.0267  0.930 
#  6 RPL31     0.0234 <ecdf> 0.03    0.930 
#  7 LAMTOR5   0.0234 <ecdf> 0.0333  0.930 
#  8 PRKAR1A   0.0316 <ecdf> 0.0333  0.930 
#  9 FGD5-AS1  0.0242 <ecdf> 0.04    0.930 
# 10 MTHFD2    0.0236 <ecdf> 0.04    0.930

# RPL29
#    gene_name    beta ecdf          p      q
#    <chr>       <dbl> <list>    <dbl>  <dbl>
#  1 HNRNPU     0.0641 <ecdf> 0.0001   0.0497
#  2 NOP58      0.215  <ecdf> 0.0001   0.0497
#  3 RNGTT      0.228  <ecdf> 0.0001   0.0497
#  4 TRIM52     0.103  <ecdf> 0.0001   0.0497
#  5 EID1       0.0654 <ecdf> 0.000200 0.0795
#  6 AC079466.1 0.0256 <ecdf> 0.001    0.248 
#  7 CLSTN1     0.153  <ecdf> 0.001    0.248 
#  8 ZFR        0.248  <ecdf> 0.001    0.248 
#  9 SPOUT1     0.119  <ecdf> 0.00140  0.289 
# 10 LRP8       0.0665 <ecdf> 0.0016   0.289 
# 11 VPS51      0.192  <ecdf> 0.0016   0.289 
# 12 CCDC9      0.0949 <ecdf> 0.00220  0.336 
# 13 WASF2      0.0634 <ecdf> 0.00220  0.336 
# 14 H2BC4      0.0397 <ecdf> 0.0026   0.344 
# 15 SNORD3A    0.0125 <ecdf> 0.0026   0.344 
# 16 NEK2       0.105  <ecdf> 0.00340  0.397 
# 17 NSUN5P1    0.0625 <ecdf> 0.00340  0.397 
# 18 PFDN5      0.0472 <ecdf> 0.0036   0.397 
# 19 NPM1       0.0241 <ecdf> 0.0038   0.397 
# 20 SNHG19     0.0586 <ecdf> 0.00420  0.417 

# EIF3J
#    gene_name       beta ecdf          p      q
#    <chr>          <dbl> <list>    <dbl>  <dbl>
#  1 ACTR3        0.0973  <ecdf> 0.0001   0.0200
#  2 BZW2         0.0865  <ecdf> 0.0001   0.0200
#  3 DNAJC21      0.132   <ecdf> 0.0001   0.0200
#  4 DR1          0.0596  <ecdf> 0.0001   0.0200
#  5 LINC01667    0.00755 <ecdf> 0.0001   0.0200
#  6 NEDD8        0.109   <ecdf> 0.0001   0.0200
#  7 PDIA4        0.0392  <ecdf> 0.0001   0.0200
#  8 RAB1B        0.189   <ecdf> 0.0001   0.0200
#  9 SERBP1       0.0555  <ecdf> 0.0001   0.0200
# 10 STRAP        0.0984  <ecdf> 0.0001   0.0200
# 11 TMEM14B      0.0640  <ecdf> 0.0001   0.0200
# 12 CTD-2643I7.4 0.172   <ecdf> 0.000200 0.0259
# 13 MRPS16       0.0515  <ecdf> 0.000200 0.0259
# 14 MTX2         0.0506  <ecdf> 0.000200 0.0259
# 15 NDUFA1       0.105   <ecdf> 0.000200 0.0259
# 16 PARP1        0.114   <ecdf> 0.000200 0.0259
# 17 PCTP         0.0730  <ecdf> 0.000200 0.0259
# 18 CSNK2A1      0.105   <ecdf> 0.000400 0.0464
# 19 TOP1         0.0868  <ecdf> 0.000400 0.0464
# 20 H2BC20P      0.0712  <ecdf> 0.0006   0.0601

# EIF2B5
#    gene_name    beta ecdf          p      q
#    <chr>       <dbl> <list>    <dbl>  <dbl>
#  1 CHASERR    0.231  <ecdf> 0.0001   0.0658
#  2 DIAPH1     0.0493 <ecdf> 0.0001   0.0658
#  3 EIF3A      0.0425 <ecdf> 0.0001   0.0658
#  4 GABPB1-AS1 0.211  <ecdf> 0.0001   0.0658
#  5 MKRN2      0.169  <ecdf> 0.0001   0.0658
#  6 SEC22B     0.0839 <ecdf> 0.0001   0.0658
#  7 U2AF2      0.0450 <ecdf> 0.0001   0.0658
#  8 ZNF207     0.0700 <ecdf> 0.0001   0.0658
#  9 BRD4       0.0543 <ecdf> 0.000200 0.0658
# 10 CCDC77     0.270  <ecdf> 0.000200 0.0658
# 11 DARS1      0.0655 <ecdf> 0.000200 0.0658
# 12 FAF1       0.0595 <ecdf> 0.000200 0.0658
# 13 GRSF1      0.0970 <ecdf> 0.000200 0.0658
# 14 NDUFA11    0.157  <ecdf> 0.000200 0.0658
# 15 RPL4       0.0889 <ecdf> 0.000200 0.0658
# 16 RPL5       0.0782 <ecdf> 0.000200 0.0658
# 17 SLIRP      0.106  <ecdf> 0.000200 0.0658
# 18 AFF1       0.0908 <ecdf> 0.000400 0.112 
# 19 ERLEC1     0.0930 <ecdf> 0.000400 0.112 
# 20 H3-3B      0.0711 <ecdf> 0.000400 0.112 

r19_mut =read_tsv("~/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPS19.all.mut.txt",col_names=c("mut_name","mut_score"))
r19_seq =read_tsv("~/y3/encode/pipeline/06_20220816/github_ex/gkm_models/gkm_out_v1/RPS19.all.seq.txt",col_names=c("name","seq_score"))
r19_ref = read_tsv("~/y3/encode/pipeline/function/gnomad/RPS19/all.seq.tsv")

inner_join(r19_ref,r19_mut) %>% inner_join(r19_seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% group_by(name,freq) %>% summarize(score = mean(mut_score))

threshold10 = inner_join(r19_ref,r19_mut) %>% inner_join(r19_seq) %>% mutate(delta = mut_score - seq_score) %>% with(quantile(delta, prob = 0.1))
threshold90 = inner_join(r19_ref,r19_mut) %>% inner_join(r19_seq) %>% mutate(delta = mut_score - seq_score) %>% with(quantile(delta, prob = 0.9))

r19_mw274_6 = inner_join(r19_ref,r19_mut) %>% inner_join(r19_seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% 
mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common") %>% rev)) %>%
mutate(delta = mut_score - seq_score) %>%
filter(name == "MW:274:6") %>% 
mutate(consequence= ifelse(delta < threshold10, "Perturbative", ifelse(delta > threshold90, "Enabling", "Intermediate")))
pdf("figures/rps19_mw274_6.lolliplot.pdf", height = 2.4, width = 5.7)
ggplot(r19_mw274_6, aes(x= pos, xend = pos, y=delta, shape = alt, color = consequence,fill=consequence)) + geom_segment(yend=0) + 
geom_hline(yintercept = 0) +
geom_point(size = 1.1) + theme_bw(base_size = 7) + facet_wrap(~freq,ncol=1,strip.position="right") +
scale_color_manual(values = c(samba_colors[1], "#bdbdbd", samba_colors[9])) + 
scale_fill_manual(values = c(samba_colors[1], "#bdbdbd", samba_colors[9])) + 
scale_shape_manual(values = c(21,22,23,24)) +
theme(strip.text.y = element_text(angle = 0, color ="white"), strip.background = element_rect(fill = "#636363"), panel.grid = element_blank())  + geom_blank(data = tibble(pos = c((r19_mw274_6$start %>% unique) + 3,(r19_mw274_6$end %>% unique)-2),consequence = "Enabling",alt="A",delta=c(-0.4,0.2)))
dev.off()



inner_join(ref,mut) %>% inner_join(seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% 
mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common") %>% rev)) %>%
mutate(delta = mut_score - seq_score) %>% group_by(freq,name) %>%  summarize(delta = mean(delta),n=n()) %>% group_by(name) %>% filter(min(delta) < 0, min(n) >1,n()>2) %>% inner_join(select(mw,name,gene_name)) %>% filter(gene_name %in% genes)  %>% arrange(gene_name,name) %>% unique %>%data.frame

inner_join(ref,mut) %>% inner_join(seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% 
mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common") %>% rev)) %>%
mutate(delta = mut_score - seq_score) %>% group_by(freq,name) %>%  summarize(delta = mean(delta),n=n())  %>% inner_join(select(mw,name,gene_name))  %>% filter(gene_name =="GRSF1")


inner_join(ref,mut) %>% inner_join(seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% 
mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common") %>% rev)) %>%
mutate(delta = mut_score - seq_score) %>% group_by(freq,name) %>%  summarize(delta = mean(delta),n=n()) %>% group_by(name) %>% filter(min(delta) < 0, min(n) >5,n()==4) %>% inner_join(select(mw,name,gene_name)) %>% arrange(gene_name,name)

inner_join(ref,mut) %>% inner_join(seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% 
mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common") %>% rev)) %>%
mutate(delta = mut_score - seq_score) %>% inner_join(select(mw,name,gene_name)) %>% group_by(freq,gene_name) %>%  summarize(delta = mean(delta),n=n()) %>% group_by(gene_name) %>% filter(min(delta) < 0, min(n) >20,n()==4) %>% arrange(gene_name)  %>% pivot_wider(names_from=freq, values_from=delta,-n) %>% arrange(singleton - common)

feature_data = inner_join(ref,mut) %>% inner_join(seq) %>% mutate(freq = ifelse(ac == 1, "singleton", ifelse(ac/an > 0.01, "common", ifelse(ac /an < 0.001, "very rare","rare")))) %>% 
mutate(freq = factor(freq, levels = c("singleton","very rare","rare","common") %>% rev)) %>%
mutate(delta = mut_score - seq_score) %>% inner_join(select(mw,name,gene_name,feature_type_top)) %>% group_by(gene_name) %>% summarize(UTR3=mean(feature_type_top == "UTR3"))

var_data %>% mutate(freq=factor(freq, levels = c("singleton","very rare","rare","common"))) %>% group_by(gene_name) %>% mutate(freq = as.numeric(freq)) %>% summarize(beta = lm(delta ~ freq) %>% coef %>% .[2])  %>% inner_join(ecdf_data %>% rename(gene_name = sample_name)) %>% rowwise %>% mutate(p = pmax(1 - ecdf(beta),1/10000)) %>% ungroup %>% mutate(q = p.adjust(p,"fdr")) %>% arrange(p) %>% inner_join(transmute(constraint, gene_name = gene,oe_lof))