// Isotropic compact pair energy. q0 zeros its virial on the rest cubic lattice.
    constexpr double q0 = @PAIR_ZERO@;
    for (int i=0;i<s.nf;++i) for (int j:neighbors[i]) {
        if (j<=i) continue;
        const V3 bond=at(x,i)-at(x,j);
        const double r=bond.norm(), q=r/R, h=1-q;
        if (h<=0) continue;
        const double a=c.surface_tension*c.surface_area_scale/c.diameter*
                       (2*volume[i]*volume[j]/(volume[i]+volume[j]));
        out.liquid_gas-=a*h*h*h*((1-q0)/3-(2-q0)*h/4+h*h/5);
        if (!deriv || r==0) continue;
        const V3 unit=bond/r;
        const V3 g=(a/R*q*(q-q0)*h*h)*unit;
        add(out.gradient,i,g);
        add(out.gradient,j,-g);
        const double curvature=a/(R*R)*((2*q-q0)*h*h-2*q*(q-q0)*h);
        if (tangent && curvature>0) {
            const double weight=std::sqrt(curvature);
            out.write_factor(out.rows,i,unit,weight,columns);
            out.write_factor(out.rows,j,-unit,weight,columns);
            ++out.rows;
        }
    }
    if (!sight.tree()) return out;
