function [AdjMat_d,V_dc,edges_d] = delaunay_2d_func(f)
%UNTITLED Summary of this function goes here
%   Detailed explanation goes here
    A = readmatrix(f);
    A = A(:,[1,2]);
    N=A(1,1);
    d0=A(2,1);
    lx=A(3,1);
    ly=A(4,2);
    data = periodic_duplicate(A(5:end,:), lx);
    DT = delaunayTriangulation(data);
    CL = DT.ConnectivityList;
    CL_sort = sortrows([CL,(1:size(CL,1))'],1:3);
    nbs = neighbors(DT);
    % CL(any(isnan(nbs), 2), :) = [];
    % nbs(any(isnan(nbs), 2), :) = [];
    % nbs_periodic = zeros(size(nbs));
    nbs_periodic = [];
    
    AdjMat_d = false(N);
    
    % update CL for periodic delaunay
    CL_periodic = zeros(size(CL));
    % CL_periodic(any(isnan(nbs), 2), :) = [];
    for i=1:size(CL,1)
        temp_tri = [];
        temp_nbs = [];

        for j=1:size(CL,2)
            if mod(CL_sort(i,j), N)==0
                CL_sort(i,j)=N;
            else
                CL_sort(i,j)=mod(CL_sort(i,j), N);
            end

            if mod(CL(i,j), N)==0
                CL_periodic(i,j)=N;
            else
                CL_periodic(i,j)=mod(CL(i,j), N);
            end
        end

        temp_row = nbs(i,:);

        if data(CL(i,1),1)>=-0.3*lx && data(CL(i,1),1)<=1.3*lx ...
                && data(CL(i,1),2)>=-0.3*ly && data(CL(i,1),2)<=1.3*ly
            AdjMat_d(CL_periodic(i,1), CL_periodic(i,2)) = true;
            AdjMat_d(CL_periodic(i,2), CL_periodic(i,3)) = true;
            AdjMat_d(CL_periodic(i,1), CL_periodic(i,3)) = true;
        end
    end
    
    for i=1:size(nbs,1)
        temp_row = nbs(i,:);
        temp_tri = [];
        temp_nbs = [];

        if data(CL(i,1),1)>=-0.2*lx && data(CL(i,1),1)<=1.2*lx ...
                && data(CL(i,1),2)>=-0.2*ly && data(CL(i,1),2)<=1.2*ly
            for k=1:1:size(CL,2)
                if mod(CL(i,k), N)==0
                    temp_tri(k)=N;
                else
                    temp_tri(k)=mod(CL(i,k), N);
                end
            end
            
            for m=1:length(temp_row(~isnan(temp_row)))
                for n=1:size(CL,2);
                    if mod(CL(nbs(i,m),n), N)==0
                        temp_nbs(m,n)=N;
                    else
                        temp_nbs(m,n)=mod(CL(nbs(i,m),n), N);
                    end
                end

                nbs_periodic(CL_sort(find((CL_sort(:,1)==temp_tri(1) & CL_sort(:,2)==temp_tri(2) & CL_sort(:,3)==temp_tri(3))|...
                    (CL_sort(:,1)==temp_tri(1) & CL_sort(:,2)==temp_tri(3) & CL_sort(:,3)==temp_tri(2))|...
                    (CL_sort(:,1)==temp_tri(2) & CL_sort(:,2)==temp_tri(1) & CL_sort(:,3)==temp_tri(3))|...
                    (CL_sort(:,1)==temp_tri(2) & CL_sort(:,2)==temp_tri(3) & CL_sort(:,3)==temp_tri(1))|...
                    (CL_sort(:,1)==temp_tri(3) & CL_sort(:,2)==temp_tri(1) & CL_sort(:,3)==temp_tri(2))|...
                    (CL_sort(:,1)==temp_tri(3) & CL_sort(:,2)==temp_tri(2) & CL_sort(:,3)==temp_tri(1)),1,"first"),4),m) =...
                    CL_sort(find((CL_sort(:,1)==temp_nbs(m,1) & CL_sort(:,2)==temp_nbs(m,2) & CL_sort(:,3)==temp_nbs(m,3))|...
                    (CL_sort(:,1)==temp_nbs(m,1) & CL_sort(:,2)==temp_nbs(m,3) & CL_sort(:,3)==temp_nbs(m,2))|...
                    (CL_sort(:,1)==temp_nbs(m,2) & CL_sort(:,2)==temp_nbs(m,1) & CL_sort(:,3)==temp_nbs(m,3))|...
                    (CL_sort(:,1)==temp_nbs(m,2) & CL_sort(:,2)==temp_nbs(m,3) & CL_sort(:,3)==temp_nbs(m,1))|...
                    (CL_sort(:,1)==temp_nbs(m,3) & CL_sort(:,2)==temp_nbs(m,1) & CL_sort(:,3)==temp_nbs(m,2))|...
                    (CL_sort(:,1)==temp_nbs(m,3) & CL_sort(:,2)==temp_nbs(m,2) & CL_sort(:,3)==temp_nbs(m,1)),1,"first"),4);
            end
        end
    end

    tri_uniq = unique(nbs_periodic);
    tri_uniq = tri_uniq(tri_uniq~=0);
    AdjMat_dc = false(size(tri_uniq,1));
    V_dc = [];
    
    for i=1:size(tri_uniq,1)
        AdjMat_dc(i, find(tri_uniq==nbs_periodic(tri_uniq(i),1))) = true;
        AdjMat_dc(i, find(tri_uniq==nbs_periodic(tri_uniq(i),2))) = true;
        AdjMat_dc(i, find(tri_uniq==nbs_periodic(tri_uniq(i),3))) = true;

        V_dc(i,1) = (data(CL_periodic(tri_uniq(i),1),1)+data(CL_periodic(tri_uniq(i),2),1)+data(CL_periodic(tri_uniq(i),3),1))/3;
        V_dc(i,2) = (data(CL_periodic(tri_uniq(i),1),2)+data(CL_periodic(tri_uniq(i),2),2)+data(CL_periodic(tri_uniq(i),3),2))/3;
    end

    AdjMat_d = AdjMat_d | AdjMat_d';
    AdjMat_dc = AdjMat_dc | AdjMat_dc';

    edges_d = get_edges(AdjMat_d,A(5:end,:),lx,ly);
    edges_dc = get_edges(AdjMat_dc,V_dc,lx,ly);
end