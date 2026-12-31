"""L08 symmetric 1g force and pitch balance using the L07 aerodynamic strips."""
import sys
import tomllib
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parents[1]
air = root.parent/'aircraft'
sys.path.insert(0,str(air))
import am02


def main():
    am02.main()
    cases = am02.read(air/'AM-02/cg.csv')
    ac = tomllib.loads((air/'frozen/AC-01/aircraft.toml').read_text())
    ag = tomllib.loads((air/'frozen/AG-01/geometry.toml').read_text())
    flight = tomllib.loads((root/'config/L07.toml').read_text())
    geom = tomllib.loads((root/'config/L02.toml').read_text())
    area = np.diff(geom['y_m']) @ (np.array(geom['chord_m'][1:])+geom['chord_m'][:-1])
    q = flight['rho_kg_m3']*flight['tas_m_s']**2/2
    tail = ag['horizontal_tail']
    xt = ag['body']['nose_x_m']-tail['quarter_mac_sta_m']
    rows = am02.read(root/'runs/L07/applied.csv')
    results = []
    for law,ref in [('Elliptical','L07E-D'),('Schrenk','L07S-D')]:
        strips = [r for r in rows if r['case_id']==ref and r['y_start_m']]
        lift = -2*np.array([float(r['Fz_N']) for r in strips])
        ref_lift = sum(lift)
        assert abs(ref_lift-geom['mass_kg']*ac['g_m_s2'])<1e-6
        xw = lift @ [float(r['x_m']) for r in strips]/ref_lift
        couple = 2*sum(float(r['My_Nm']) for r in strips)
        for case in cases:
            x = float(case['x_m'])
            weight = float(case['gross_kg'])*ac['g_m_s2']
            # Upward positive, nose-up positive. Free couple stays fixed at L07 q.
            lh = ((xw-x)*weight+couple)/(xw-xt)
            lw = weight-lh
            mw, mh = lw*(xw-x), lh*(xt-x)
            force_error = lw+lh-weight
            moment_error = mw+mh+couple
            assert max(abs(force_error),abs(moment_error))<1e-6
            results.append([case['case_id'],law,case['percent_mac'],x,xw,xt,weight,lw,lh,
                            lw/(q*area),lh/(q*tail['gross_area_m2']),100*(lw/weight-1),
                            lw/ref_lift,couple,mw,mh,force_error,moment_error])
    out = root/'runs/L08'
    out.mkdir(exist_ok=True)
    am02.write(out/'balance.csv',
               'case_id law percent_mac xcg_m xwing_m xtail_m weight_N wing_up_N tail_up_N '
               'CL_wing CL_tail_freestream wing_extra_pct L07_lift_scale couple_Nm '
               'wing_lift_My_Nm tail_My_Nm residual_N residual_Nm',results)


if __name__ == '__main__':
    main()
