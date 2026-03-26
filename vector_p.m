function de = vector_p(v1, v2, Lx, Ly)
    de = v2 - v1;
    if de(1,1) > Lx/2.0
        de(1,1)=de(1,1)-Lx;
    elseif de(1,1) <= -Lx/2.0
        de(1,1)=de(1,1)+Lx;
    end
    if de(1,2) > Ly/2.0
        de(1,2)=de(1,2)-Ly;
    elseif de(1,2) <= -Ly/2.0
        de(1,2)=de(1,2)+Ly;
    end
end