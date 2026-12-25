#!/usr/bin/env python3
"""محاسبهٔ مستقل شفت A (طراحی اجزا ۱) - برای مقایسه با صفحهٔ تعاملی.
واحدها: mm, N, MPa. ورودی‌ها را در بخش INPUT عوض کنید."""
import math, json, sys
# ---------------- INPUT ----------------
hp=68; rpm=13500; d=20; e=150; lam=1.0; kap=1.0          # l=lam*e, c=kap*e
Su=690; Sy=345; T_C=125; ny_target=3.2
R_gear=90.0          # شعاع گام C و D (mm)
share=0.5            # سهم توان دندهٔ C از ۹۶٪
direction=+1         # +1 موافق ، -1 مخالف
# Kt از نمودارها (تقریبی): نام، x/e یا تابع، قطر، Kt خمشی، Kt پیچشی، r/D
# ----------------------------------------
def kd_temp(tc):
    F=tc*1.8+32
    return .975+.432e-3*F-.115e-5*F**2+.104e-8*F**3-.595e-12*F**4
def run(hp=hp,rpm=rpm,d=d,e=e,lam=lam,kap=kap,direction=direction,verbose=False):
    l,c=lam*e,kap*e; L=3.15*e+l+c
    xc=1.25*e+l/2; xd=1.65*e+l+c; s_=1.25*e; mid=1.25*e+l+c/2; st=1.25*e+l+c
    def dia(x):
        r=.25*d; u=x-mid
        if x<.1*e or x>L-.1*e: return .75*d
        if x<s_ or x>st: return d
        if x<s_+l: return 4*d
        return 3*d-(2*math.sqrt(r*r-u*u) if abs(u)<r else 0)
    w=rpm*math.pi/30; T=.96*hp*745.7/w*1000
    gears=[(xc,T*share),(xd,T*(1-share))]
    t25=math.tan(math.radians(25))
    F=[]
    for (x,t),ang in zip(gears,(0,90)):
        Wt=2*t/(2*R_gear); Wr=Wt*t25; f=math.radians(ang)
        F.append((x,(direction*Wt*math.sin(f)-Wr*math.cos(f), -direction*Wt*math.cos(f)-Wr*math.sin(f)),t))
    NS=400
    def beam(loads):
        RA=-sum(Fv*(L-a) for a,Fv in loads)/L; h=L/NS; M=[];th=[];y=[];t=0;wy=0;V=[]
        for i in range(NS+1):
            x=i*h; q=RA; m=RA*x
            for a,Fv in loads:
                if x>a: q+=Fv; m+=Fv*(x-a)
            M.append(m); V.append(q)
            if i:
                EI=207000*math.pi*dia(x-h/2)**4/64
                n=t+(m+M[i-1])/2/EI*h; wy+=(t+n)/2*h; t=n
            th.append(t); y.append(wy)
        cc=y[NS]/L
        return dict(V=V,M=M,th=[q-cc for q in th],y=[q-cc*i*h for i,q in enumerate(y)])
    masses=[(a,7850e-9*math.pi/4*(2*R_gear)**2*20) for a,_ in gears]
    masses+=[((i+.5)*L/40,7850e-9*math.pi/4*dia((i+.5)*L/40)**2*L/40) for i in range(40)]
    B=[beam([(a,f[k]) for a,f,_ in F]+([(a,-m*9.81) for a,m in masses] if k else [])) for k in (0,1)]
    def at(arr,x):
        u=min(NS,max(0,x/L*NS)); i=min(NS-1,int(u)); return arr[i]+(arr[i+1]-arr[i])*(u-i)
    Mx=lambda x: math.hypot(at(B[0]['M'],x),at(B[1]['M'],x))
    Tq=lambda x: sum(t for a,_,t in F if x<=a+1e-6)
    ka=1.58*Su**-.085; kd=kd_temp(T_C); ke=.897; u=Su/6.895
    sq=lambda c0,c1,c2:(c0-c1*u+c2*u*u-2.67e-8*u**3)*math.sqrt(25.4)
    fa=(.86*Su)**2
    def station(name,x,D,Kt,Kts,rr):
        r=rr*D; Kf=1+(Kt-1)/(1+sq(.246,3.08e-3,1.51e-5)/math.sqrt(r)); Kfs=1+(Kts-1)/(1+sq(.19,2.51e-3,1.35e-5)/math.sqrt(r))
        kb=1.24*D**-.107 if D<=51 else 1.51*D**-.157
        Se=ka*kb*kd*ke*.5*Su; M=Mx(x); Tt=Tq(x)
        sa=Kf*32*M/(math.pi*D**3); sm=math.sqrt(3)*Kfs*16*Tt/(math.pi*D**3)
        X=sa/Se; Y=sm/Su
        ger=(-X+math.sqrt(X*X+4*Y*Y))/(2*Y*Y) if Y else 1/X
        return dict(name=name,x=x,D=D,M=M,T=Tt,Kf=Kf,Kfs=Kfs,Se=Se,sa=sa,sm=sm,sod=1/(X+sm/Sy),good=1/(X+Y),ger=ger,asme=1/math.hypot(X,sm/Sy),ny=Sy/math.hypot(sa,sm))
    S=[('A',.1*e,.75*d,1.35,1.2,.267),('Cl',s_,d,1.4,1.2,.3),('Cr',s_+l,3*d,1.65,1.35,.1),('groove',mid,2.5*d,1.8,1.4,.1),('step',st,d,1.5,1.25,.2),('D',xd,d,1,1,.02),('B',L-.1*e,.75*d,1.35,1.2,.267)]
    return [station(*a) for a in S],L,T
if __name__=='__main__':
    rows,L,T=run()
    print(f'L = {L:.1f} mm   T = {T/1000:.2f} N·m')
    for r in rows: print(f"{r['name']:7s} x={r['x']:7.1f} M={r['M']/1000:7.2f} T={r['T']/1000:6.2f} sa={r['sa']:7.2f} sm={r['sm']:7.2f} n_sod={r['sod']:6.2f} n_ger={r['ger']:6.2f} n_y={r['ny']:6.2f}")
    if len(sys.argv)>1: json.dump(rows,open(sys.argv[1],'w'))
