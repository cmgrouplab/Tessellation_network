function de = vertex_p(v, Lx, Ly)
    vx = v(1,1);
    if vx >= Lx
        vx=vx-Lx;
    elseif vx < 0
        vx=vx+Lx;
    end
    vy = v(1,2);
    if vy >= Ly
        vy=vy-Ly;
    elseif vy < 0
        vy=vy+Ly;
    end
    de = zeros(1,2);
    de(1,1) = vx;
    de(1,2) = vy;
end

