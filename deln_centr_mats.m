files = dir("./N10000_configs_GaussianPairStat/*.txt");
for file = files'
    [filepath,filename]=fileparts(file.name);
    f = "./N10000_configs_GaussianPairStat/"+file.name;
    [A,V,e] = delaunay_2d_func(f);

%     writematrix(H2, "./deln_centr_mats/"+filename+"_deln_centr_adj_mat.txt");
%     writematrix(DistMat_dc, "./deln_centr_mats/"+filename+"_deln_centr_dist_mat.txt");
%     writematrix(D2, "./deln_centr_mats/"+filename+"_deln_centr_inv_dist_mat.txt");
%     writematrix(D3, "./deln_centr_mats/"+filename+"_deln_centr_exp_dist_mat.txt");

    writematrix(e, "./deln/"+filename+"_deln_edges.txt", 'delimiter','\t');
    clear
end