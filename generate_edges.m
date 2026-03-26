files = dir("./*.txt");
for file = files'
    [filepath,filename]=fileparts(file.name);
    f = "./"+file.name;
    [AdjMat_dc,V_dc,edges_dc] = delaunay_2d_test(f);

    writematrix(edges_dc, "./deln_centr_edges/"+filename+"_deln_centr_edges.txt", 'delimiter','\t');
    clear
end