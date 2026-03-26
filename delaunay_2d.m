files = dir("../data/*.txt");
for file = files'
    [filepath,filename]=fileparts(file.name);
    data = readmatrix("../data/"+file.name);
    N = size(data,1);
    l = 1;
    data = periodic_duplicate(data, l);
    D=delaunay(data);
    DT=delaunayTriangulation(data);
    
    AdjMat_d = false(N);
    DistMat_d = zeros(N);
    
    % update D for periodic delaunay
    D_periodic = zeros(size(D));
    for i=1:size(D,1)
        for j=1:length(D(i,:))
            if mod(D(i,j), N)==0
                D_periodic(i,j)=N;
            else
                D_periodic(i,j)=mod(D(i,j), N);
            end
        end
        
        % adjacency matrix for delaunay
        AdjMat_d(D_periodic(i,1), D_periodic(i,2)) = true;
        AdjMat_d(D_periodic(i,2), D_periodic(i,3)) = true;
        AdjMat_d(D_periodic(i,3), D_periodic(i,1)) = true;
        
        % distance matrix for delaunay
        DistMat_d(D_periodic(i,1), D_periodic(i,2)) = pdist2(data(D(i,1),:), data(D(i,2),:));
        DistMat_d(D_periodic(i,2), D_periodic(i,3)) = pdist2(data(D(i,2),:), data(D(i,3),:));
        DistMat_d(D_periodic(i,3), D_periodic(i,1)) = pdist2(data(D(i,3),:), data(D(i,1),:));
    end
    
    AdjMat_d = AdjMat_d | AdjMat_d';
    DistMat_d = DistMat_d + DistMat_d';
    
    % distance matrix for delaunay without periodic b.c.
%     DistMat_d = zeros(N);
%     temp_AdjMat_d = tril(AdjMat_d,-1);
%     [row_d,col_d] = find(temp_AdjMat_d==1);
%     for i = 1:size(row_d,1)
%         DistMat_d(row_d(i), col_d(i)) = pdist2(data(row_d(i),:), data(col_d(i),:));
%     end
%     DistMat_d = DistMat_d + DistMat_d';
    
    % coordinates for delaunay centroid
    for i=1:size(D,1)
        V_periodic(i,1)=(data(D(i,1),1)+data(D(i,2),1)+data(D(i,3),1))/3.0;
        V_periodic(i,2)=(data(D(i,1),2)+data(D(i,2),2)+data(D(i,3),2))/3.0;
    end

    % coordinates for delaunay centroid without periodic b.c.
    V_cnt=0;
    for i=1:size(D,1)
        if max([D(i,1),D(i,2),D(i,3)])<=N
            V_cnt=V_cnt+1;
            V(V_cnt,1)=(data(D(i,1),1)+data(D(i,2),1)+data(D(i,3),1))/3.0;
            V(V_cnt,2)=(data(D(i,1),2)+data(D(i,2),2)+data(D(i,3),2))/3.0;
        end
    end

    NV = size(V,1);
    AdjMat_dc = false(NV);
    DistMat_dc = zeros(NV);
    nbs = neighbors(DT);
    nbs_periodic = zeros(size(nbs));
    % improve loop?
    for i = 1:size(nbs,1)
        for j = 1:size(nbs,2)
            if mod(nbs(i,j), NV)==0
                nbs_periodic(i,j)=NV;
            else
                nbs_periodic(i,j)=mod(nbs(i,j), NV);
            end
%             if ~isnan(nbs(i,j)) && D(i,1)<=N && D(i,2)<=N && D(i,3)<=N ...
%                     && D(nbs(i,j),1)<=N && D(nbs(i,j),2)<=N && D(nbs(i,j),3)<=N
%                 AdjMat_dc(i, nbs(i,j)) = true;
%             end
        end
        
        % adjacency matrix for delaunay centroid
        AdjMat_dc(mod(i,NV), nbs_periodic(i,1)) = true;
        AdjMat_dc(mod(i,NV), nbs_periodic(i,2)) = true;
        AdjMat_dc(mod(i,NV), nbs_periodic(i,3)) = true;
        
        % distance matrix for delaunay centroid
        DistMat_dc(mod(i,NV), nbs_periodic(i,1)) = pdist2(V_periodic(i,:), V_periodic(nbs(i,1),:));
        DistMat_dc(mod(i,NV), nbs_periodic(i,2)) = pdist2(V_periodic(i,:), V_periodic(nbs(i,2),:));
        DistMat_dc(mod(i,NV), nbs_periodic(i,3)) = pdist2(V_periodic(i,:), V_periodic(nbs(i,3),:));
    end
    
    AdjMat_dc = AdjMat_dc | AdjMat_dc';
    DistMat_dc = DistMat_dc + DistMat_dc';
    
    % distance matrix for delaunay centroid
%     DistMat_dc = zeros(size(D,1));
%     temp_AdjMat_dc = tril(AdjMat_dc,-1);
%     [row_dc,col_dc] = find(temp_AdjMat_dc==true);
%     for i = 1:size(row_dc,1)
%         DistMat_dc(row_dc(i), col_dc(i)) = pdist2(V(row_dc(i),:), V(col_dc(i),:));
%     end
%     DistMat_dc = DistMat_dc + DistMat_dc';
    
    if contains(filename,"hip-")
        writematrix(AdjMat_d, "../delaunay/hip/"+filename+"_deln_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_d, "../delaunay/hip/"+filename+"_deln_dist_mat.txt", 'delimiter','\t');
        writematrix(AdjMat_dc, "../deln_centr/hip/"+filename+"_deln_centr_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_dc, "../deln_centr/hip/"+filename+"_deln_centr_dist_mat.txt", 'delimiter','\t');
        writematrix(V, "../deln_centr/hip/"+filename+"_deln_centr_vertices.txt", 'delimiter','\t');
    
    elseif contains(filename,"Poisson_distribution")
        writematrix(AdjMat_d, "../delaunay/poisson/"+filename+"_deln_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_d, "../delaunay/poisson/"+filename+"_deln_dist_mat.txt", 'delimiter','\t');
        writematrix(AdjMat_dc, "../deln_centr/poisson/"+filename+"_deln_centr_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_dc, "../deln_centr/poisson/"+filename+"_deln_centr_dist_mat.txt", 'delimiter','\t');
        writematrix(V, "../deln_centr/poisson/"+filename+"_deln_centr_vertices.txt", 'delimiter','\t');
   
    elseif contains(filename,"RSA_Config.2d.N10000")
        writematrix(AdjMat_d, "../delaunay/rsa/"+filename+"_deln_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_d, "../delaunay/rsa/"+filename+"_deln_dist_mat.txt", 'delimiter','\t');
        writematrix(AdjMat_dc, "../deln_centr/rsa/"+filename+"_deln_centr_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_dc, "../deln_centr/rsa/"+filename+"_deln_centr_dist_mat.txt", 'delimiter','\t');
        writematrix(V, "../deln_centr/rsa/"+filename+"_deln_centr_vertices.txt", 'delimiter','\t');
    
    elseif contains(filename,"stealthy-0.20")
        writematrix(AdjMat_d, "../delaunay/stealthy_0.2/"+filename+"_deln_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_d, "../delaunay/stealthy_0.2/"+filename+"_deln_dist_mat.txt", 'delimiter','\t');
        writematrix(AdjMat_dc, "../deln_centr/stealthy_0.2/"+filename+"_deln_centr_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_dc, "../deln_centr/stealthy_0.2/"+filename+"_deln_centr_dist_mat.txt", 'delimiter','\t');
        writematrix(V, "../deln_centr/stealthy_0.2/"+filename+"_deln_centr_vertices.txt", 'delimiter','\t');
    
    elseif contains(filename,"stealthy-0.40")
        writematrix(AdjMat_d, "../delaunay/stealthy_0.4/"+filename+"_deln_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_d, "../delaunay/stealthy_0.4/"+filename+"_deln_dist_mat.txt", 'delimiter','\t');
        writematrix(AdjMat_dc, "../deln_centr/stealthy_0.4/"+filename+"_deln_centr_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_dc, "../deln_centr/stealthy_0.4/"+filename+"_deln_centr_dist_mat.txt", 'delimiter','\t');
        writematrix(V, "../deln_centr/stealthy_0.4/"+filename+"_deln_centr_vertices.txt", 'delimiter','\t');
    
    elseif contains(filename,"stealthy-0.49")
        writematrix(AdjMat_d, "../delaunay/stealthy_0.49/"+filename+"_deln_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_d, "../delaunay/stealthy_0.49/"+filename+"_deln_dist_mat.txt", 'delimiter','\t');
        writematrix(AdjMat_dc, "../deln_centr/stealthy_0.49/"+filename+"_deln_centr_adj_mat.txt", 'delimiter','\t');
        writematrix(DistMat_dc, "../deln_centr/stealthy_0.49/"+filename+"_deln_centr_dist_mat.txt", 'delimiter','\t');
        writematrix(V, "../deln_centr/stealthy_0.49/"+filename+"_deln_centr_vertices.txt", 'delimiter','\t');
    end
    
    % triplot(DT,data(:,1),data(:,2));hold on
    % axis([0.0 l 0.0 l]);
    % axis square;
    % set(gca,'xtick',[],'ytick',[]);
    % box on;

    % AdjMat_dc = sparse(double(AdjMat_dc));
    % gplot(AdjMat_dc,V);hold on
    % plot(data(:,1), data(:,2), '.', 'Markersize', 5)
    
end