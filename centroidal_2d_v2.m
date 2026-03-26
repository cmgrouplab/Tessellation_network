function [V1,H2,DistMat_dc] = centroidal_2d_v2(A,N,Lx,Ly,H1)
%UNTITLED4 Summary of this function goes here
%   Detailed explanation goes here
%A=dlmread('./vertex_honeycomb.txt');
vertex=A(5:4+N,:);
%H1=dlmread('./connectivity_matrix_honeycomb.txt');
Nb = sum(H1,2);
ct = max(Nb);
H=zeros(N,ct);
for i = 1:N
    t = 1;
    for j = 1:N
        if H1(i,j) == 1
            H(i,t) = j;
            t = t + 1;
        end
    end
end

t=0;

for i=1:N
    for j=1:Nb(i)
        v2=H(i,j);
        for k=1:Nb(v2)
            v3=H(v2,k);
            if H1(v3,i)==1
                t=t+1;
                C(t,1)=i;C(t,2)=v2;C(t,3)=v3;
            end
        end
    end
end

C1=sort(C,2);
C=unique(C1,'rows');

Nv=size(C,1);

H2=zeros(Nv,Nv);
for i=1:Nv
    for j=1:Nv
        b = intersect(C(i,:),C(j,:));
        if size(b,2) == 2
            H2(i,j) = 1; H2(j,i) = 1;
        end
    end
end

V1=zeros(Nv,2);
for i=1:Nv
    vt1=vertex(C(i,1),:);
    vt2=vector_p(vt1,vertex(C(i,2),:),Lx,Ly)+vt1;
    vt3=vector_p(vt1,vertex(C(i,3),:),Lx,Ly)+vt1;
    vc=(vt1+vt2+vt3)/3.0;
    vc=vertex_p(vc,Lx,Ly);
    V1(i,:)=vc;
end

DistMat_dc = zeros(size(H2,1));
%D2 = zeros(size(H2,1)); D3 = zeros(size(H2,1));
temp_AdjMat_dc = tril(H2,-1);
[row_dc,col_dc] = find(temp_AdjMat_dc==1);
for i = 1:size(row_dc,1)
    if abs(V1(row_dc(i),1) - V1(col_dc(i),1)) > 0.5*Lx
        dx = Lx - abs(V1(row_dc(i),1) - V1(col_dc(i),1));
    else
        dx = abs(V1(row_dc(i),1) - V1(col_dc(i),1));
    end
    if abs(V1(row_dc(i),2) - V1(col_dc(i),2)) > 0.5*Ly
        dy = Ly - abs(V1(row_dc(i),2) - V1(col_dc(i),2));
    else
        dy = abs(V1(row_dc(i),2) - V1(col_dc(i),2));
    end
    DistMat_dc(row_dc(i), col_dc(i)) = sqrt(dx^2+dy^2);
    %D2(row_dc(i), col_dc(i)) = 1/sqrt(dx^2+dy^2);
    %D3(row_dc(i), col_dc(i)) = exp(-sqrt(dx^2+dy^2));
end
DistMat_dc = DistMat_dc + DistMat_dc';
%D2 = D2 + D2';
%D3 = D3 + D3';

% writematrix(DistMat_dc, 's0.49_1_deln_centr_dist_mat.txt');
% writematrix(D2, 's0.49_1_deln_centr_inv_dist_mat.txt');
% writematrix(D3, 's0.49_1_deln_centr_exp_dist_mat.txt');

end