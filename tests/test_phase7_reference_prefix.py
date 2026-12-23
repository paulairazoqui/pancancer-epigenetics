"""Frozen arithmetic vector only. Reconstruct the old format in disposable storage."""
import base64, hashlib, zlib
import json
from decimal import Decimal, localcontext
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from pancancer_epigenetics import phase7_connectivity as mc
from pancancer_epigenetics import phase7_downstream as downstream
from pancancer_epigenetics.utils.file_checks import calculate_sha256


def fixture(root):
    from pancancer_epigenetics import phase7_execution as phase7
    run=root/"run"
    attempt=run/"r701-example"
    attempt.mkdir(parents=True)
    perts=[f"x{i:05}" for i in range(7914)]
    programs=["a","b"]
    ordered=[[a,b] for a in programs for b in perts]
    family=dict(perturbagen_ids=perts,ordered_keys=ordered,order="program-major catalog order, then pert_id ascending",
                fingerprint=phase7.fingerprint("primary-family",ordered))
    spec=dict(primary_family=family,programs=[dict(program_id=k) for k in programs],
              sequential_monte_carlo=dict(exceedance_target_h=20),multiplicity=dict(final_bmax=3243721))
    def store(path,obj):
        path.write_text(json.dumps(obj,sort_keys=True),encoding="utf8")
        return calculate_sha256(path)
    authority=mc.identity("fixture",spec)
    scope=mc.identity("sample",authority)
    file=root/"metadata.json"
    key=store(file,dict(execution_specification=spec,execution_fingerprint=authority))
    folder=root/scope
    path=folder/"calibration"/"batch"/"envelope.json"
    path.parent.mkdir(parents=True)
    digest=store(path,dict(authority=authority,execution_identity=scope,h=20,bmax=3243721))
    cal=dict(attempt=attempt.name,files={path.relative_to(root).as_posix():digest},native=dict(envelope_sha256=digest))
    obs=dict(attempt=attempt.name,native=dict(observed_sha256=mc.identity("observed",scope)))
    store(attempt/"calibration.json",cal)
    store(attempt/"observed.json",obs)
    store(run/"state.json",dict(approvals={"701:observed":dict(evidence=cal),"701:randomization":dict(evidence=obs)},
        notebooks={"701":dict(attempts=[dict(id=attempt.name)]),"700":dict(result=dict(registered={
        "phase7.700.analysis_metadata":dict(path=file.name,sha256=key)}))}))
    # Original counters only, without identifiers, results, paths or authority.
    compressed=(
        b"c-pO91-w<o)}M9aHkUepgc5>EBOr|mh$x6+pcn|EVt_3sc7WKTV&Jnou)Foy`Y=(k<JtA>{JxnpGiTPUJ$vt&ecAr-o^y6hto*Mv"
        b"YZxmZz>*HI&O_w?^c%f4asnKm#7A&ngnod?N9JrC0BIX(5Rjit2LK#x5D#?q1(I7FH=OPfbG8X00|1d>1?CtP=j?g5(A-9vnQ%Wq"
        b"+#K8O0N2IQSH_Q7@B!xG<|Cw%TiOF7qXNm7r&B{5IpZ+~<{)fHVi^|0qv_28=R|?mSXqn)5I87JJ0S2Hh)zceX#m6ytDCOD!QGHJ"
        b"^2wy^;0H(@0q~oD@EA&1W#gYfv$4|v5w-zlk1-_N<=0+-0R9c4Xsu;5dx2MrAei<EnfZxOa42hVDNeTnbBIPrdbn4wAz|{se_B$7"
        b"5M&hLE=3M;ya%zm64K`)g;gPqrjxaWXYU~G-H9p@(iJs+hl6^+afj2O0IS8|U_q8>g{8`8h%+w(1S>dy2VZ@gMARNy7kr+ltd5{o"
        b"B%3DSqgj352ClJ$RI@BWc!R%-5;Hqdj!6*1z#v}Xfx{&MhbIOxq9oov0S_^j>QQ*BK%kx@xak0ry#Yv?R!E>|h&CQ#$H!MC1CcQy"
        b"$`umzwm&zyDIHREK(gQgWM`&~M5;1_SV@HBu&*|PRdWgWnS${Y1ujn=;#mTmeuJmL^fpvn^Z_o^!~OhZeoTK`#Xn6&d?4N4cgQwh"
        b"O%1Vf3R1y~P`f{dm%+~q_aI&HRcL`ewKt|>+fU#j-926nG1y@$hd2yq0GI0U&<{RnNM@u0l4W1A5=bKmK;sS`7*#6#2yUeUQ9+k&"
        b"tia1<0v`-3hC9H+00)1pC7I-X0EPhE)dkK$qCFb1_aMc=1BVa+pJ4_@0o2r4g@~^Rfn)AtwR;&N@iPIwzM2O}l0xFX8USLwX&-Y1"
        b"((G7hiY5T}^TET;O?1;!jCO#EV1P`M<%Nl)dr07R+kx}|GI`1AqYd#~3Q4*lj{n`}X*v=IX=LLhNpNdv51a*(tW!V8JB3;S(#0`z"
        b"BJNRCG|W~2AC68l86eGij<<*ti78bMLpo)qIxH9!1?Cd~_Tnf=WqE*9V=)GlAqZ1iWZbJ8DHgKR*a2_EHGUj|n-+>ix@?p*{j;hf"
        b"gWwBU_zfAPi)u)5(|`pAF`Pm+lgr?bc*LvoIMWHzNgUD;F7Pq*A?#jo{2vkxH1Oh%c-98UWH<VTdBDSD@waNg%U6xN(YGVu(ba%{"
        b"g#u@ur0w_QkXE=p153=+k-!E(Q{)^Z351l$dK1!Xz!TU6pYigbS#SlFAx1~Xb3IE*Luv{^K(hG>j*pN^rjVkCy(l%^(DI%6rubdX"
        b"+3@soecq5Lr6A7QB6I}_$qNwZK?5X7NJzBp)9ngBWWl#hmTLnx(g^8xA$Verv?bsv2(lyKUYZudZ9sP>C_)HgGDX3!D~XZNwBA6I"
        b"Ih|zTK#B;3w2zKnfqN_yQ*t2DVS;$7OXF5ZR!Lb=DDaBfxiAGt!O47S8vKDxpo#~Q!4xkSD};vAOw#03GoQR?YHKA$wtQj2aKr+V"
        b"@}9kwYsLiWxHtpYSy*(;GPD;G{BB6$4{$kW5Mc59MPg#|V|}b+XV^PEb0$W|#F}hPNHO;`2x7SvNQ4PIox7AV@|`&F5nmzd)Atcg"
        b"fxLV~Kr|i)@fnS=E=|0*03iY(PKo;)`gD>ZX0b$Yd$M3&EJWePxdg<VfFw}`!I(r4Y7xhP5YM>Y`4~wcEcgwupA<^dq!2Vs9@v&c"
        b"*ZQIwvBU;0n+RB@P>>^B2Pxi2dQM5KoK8jWJpIRnR09+7^^Y)sqk*>F<!S0Br!0bp%^7C_M5Z{*7JzIZC#0W(5OdQ*=*GEBv93EL"
        b"8RC$D@FZj@rRLoD;xC!k(twu@nEKLa9GfLT9sZ)*b1{ua!i&FW?k{N>$q97xF(d?f98&=CodlNVB3rT_ViL~4mrs&VI7k%~DNFw%"
        b">5(3s&Rk9!UZ<kj6by({{tf+17#g&j1@g*>Wm@^Qf|gnVYDUv!0IO7-(F1s4BY;zykY?J;QUKjvnFP}hN*=a`(yO~GL3M280pVe="
        b"*BSy~>=;NwgB&{2Ng!&7j33ZuTTi0vf1R@jsDEk>?Rl<r+h{A*D*$jp0WL%lbGKR07|GTGh+5775pSl_NZdtYZi7ussND>8*R&Zd"
        b"*<ei$=;?+EOPE2xG+#Mip)nxF0AQvvgn%Aw8I0xyBxL{)TY{O%O0U6OVCWwZS7Oq)V`Vn!Aht&r8HrH22@R(um(UpK0}VHR2BKW6"
        b"%Lo;(un5>QOQe-Wy|!S}tV^e#QYl1d6Ui|$yV#-x<o*HJiRPvkbo6oOz%JhaKm|+0bhp!P0n0erKh#2?Gsz%2j}{9ciDSfsr6x?*"
        b"O{c+zr2&9h{Y3h}=ny<GQH<UuPpi2=%?A>gi*P}Oe}P1EE#+mEh5+VR+gTALwmt()thk-b=n<eOKA5@_V9_v^$d!qyyi-YKu%S=e"
        b"OfZVmmZm811PpAuf{1h%nF3H%YID9Lo{hS0Pa9YQjG1SHVJaYzGBgMbz@~mcPqrx54WWT+$yu}mfHe((1^f`*V<-zK3j;VJ7>3=D"
        b"sRZ^M*kwt;A~Ue<C!_cPn|rouM$##gM1VQfQh!Kf5Y=I64Ip9<Y|9HA23l0QS-Q~{KE#<e`VAmq!2=a<jwqU?i>z@03R_}=q)xJ%"
        b"xQMO-7MnE>L{-t)zp+r5JtbglJg^K?hJ_W7YBAV6azg%KKbcuAWDqfN80H}}n1CggMHJL<peCAwVt_C-k+DQGW9JL#<p|Nklw@lF"
        b"TZy6ZbjWrqu5W8d%VGoD`LX3D;%MxPMHC}|V<{;z6tQKD(wl9KZWIe<Sxgj`35Y!tM|d4;9ESZILOE2e6TY$a32q~@zQMWZ$uI~o"
        b"+t#)WQDBjYMe@dCB)UifIRjQ3fY}}~Es|nAj`*|4>n2I)z@jRV;QPj|p{f$Q5J*&1v^PW*A2#o7R&WSa#5K&75#k8IgV6)na{%ns"
        b"*|rX|r<2*_7?HJLQL*I}f;H{{0FJa0(?W<C@OI(@SUxS*NWdKCv2B$jEe*(Fa!3t3ZxI78K+tP!gyUd1%^?A5`(a-JQ-+P7gH3f{"
        b"FVKwq&$7e8o{LEQ795t5jS107Cn;18LkO8BhT^byY$<cF6=g&%*iEDO6XNbDS`tA7NUJc>SUx8vNaEC3b}2PrfmlS?C$`-nj6JX@"
        b"I7eLRh_!>@5NfX3B}@{QL1NU#8g-IZ0$|(RR5)1v5t?VfVgsujizpa%TP??tVXYF48d)w3FxwLY3b2q=IiPL}*bI#ow`GuljpEw="
        b"6hxe*sEo5ZXd$k4C&5mI1?M$Jii1TDmgfXGi0Tjth!GJQ2{trnd-+J>1BO<q`X}xT@$~@DFyNu1N*NIcI4U9<{KRrofCyCL6_6OG"
        b"#pn=83@6GF!^##h5y=9ySICA33(+8EBJPm`AY=fs=?7q2%(i?0Yq+sxfW<d}WljMjP>w5G0T>p{HdNy9sw{jOuoghV(S}&SA|<fx"
        b"3F740h5a1S3ESAB{)!c4p{wU9Vn8?_0HTR>mPZk@e9&S*8&g6fN(Gb!5m_cV5UARIi!1Lh;uru#qeNiiv{)2HBgRPo5!etSg=n4l"
        b"AEU^;HTcN!!i-}?B1G^RJ3|48*0je5Y=;|Y>E9^6Xv2=gaswOACu?@V2Fw7W@UQI`LQ0Gos1&w6bVqtcBo<*~UjR0vVAeyB8rZlr"
        b"MEokZQo%7P5?{0ZaU{2Z+(|SWL5(eA%`);V@Ck9fWk<UJTS5<!pgJ+NBI#pb!{!*^jv$oS&H|uLt$R%q$)L2tQ9$rW0E{N!2H+4X"
        b"U;xzCesN_CtSE<#tuvQfNvsQEUy)!DAlDiqo+1*-jsoM3Ok;3Y_XbBkSVSX%rMql6##U_r5qv+AqXQ1z9M#f5^Bio%5Ft?{4rq7Q"
        b"fLJVw-`G(t%Jq?{1KSn0qbuO5LSY4gDd22Th3yJOD}dVA9?_AM`mkV$xMSF(14cY1AV!B}MiTzAqraBn=r-kuIKg(L1(jeYG4eJX"
        b"s30Z?iLq0lEk;EF84c=eyS!MiVGjbqVTaq1XJi{0jKXF%U`1eJYh;O3WsHDuc6`b9m2AC0!>hKv?Fg_yM8#82GokLHdpQQs7>z^p"
        b"gHv2FVk(2>Q!yuSg<YShWoDb~X6W%aQPhgWEiq~dc2)-fVJ*zG;7B?n=?iq&86{#09s#3xbtK>1R>Dy>02{XiI~ONHJiv(OLs>7H"
        b"K0(3+IAV?d1G~i*{0!JWj>&zF0WiokQr`f8WK>`-iz*8nVY2Kwf^gf8EUo<l4g&`m^(8ELlqN}G44c^zJQ|<2;(<8Hh~Qa((LWoa"
        b"Cinm#B*C&{AQA|$%tNrl$98}XKg5!E7>)+INeeJK9SFLznF5G*h$3~4+&V_`b|SG!yOCfg7+9Dn#3lMeG<*~pwn#RtQ73kS6t!)L"
        b"<qy$ft^|^ZvJ^O^7fwu})L{qFZ6-t-8K<n-N|LxL6sWgCl@T)_3gQ7oGY+HEU}uLh3nB)fBGb-00Wx+dvkVwSw=)42F}_&D--2jn"
        b"h9j8>NGQn;c0e?fp8f-3c7ip!;4Y6zpd|tqIucHR*pN<p90&wUhAEob3^+|T+EV~W-YGF_8Hsg~ToN4U1v?2B<qiT3tS}PSKuJ|J"
        b"e~LxZ+Z+oTz~MO~60@93Ot!?(wGw=ovjQ#v002$EX3_W)IMS?bb1@1@(-b9)huZkFjk189Nr`eetdwgK-HCCBStP#(2+#r~A0LA%"
        b"V5fvyG+^sbd$?UG6cI-xs^oC$8c;OFm8`)cD6I8<3}}L#)nGdm*zhBueIyBi5qmHih>Jp5#HEVK@3I8|NfwRLt`#xHP%1KXn3Yp%"
        b"Vc<X={s{JFnb;6rwgAL=XO#WyKp_By<-lIdYo`eUo;M7xP`KJ5`>hxT1u5*jFl%`NMQ4d29j$#6kzRo8GZL}_47E{f956IRj2SyT"
        b"MLd^C2_7p$$YKvHI{?6)r3bEzGP~jd*aPWMl;Eh|5?!)H(nW2qv!gyyuD4BrNXnc8^n^$iS}ZESw!Ce8CyEOKb4HSE+uO$I>?Bp@"
        b"D8&(Vl9+q#Q3N<=5j!7aQ1+@7AnTp5UbpdlVonhKL$_>W4$#j|JqF5a)(Qd3YIZF30<beMNH(`+&;cWQjgcUadyNi_idnh<Xtq7U"
        b"SE9&+J7e2kzrrFF>1>10_7m;2pa@PI$vVRt2*6rt0wiS`ND68svl(X^(ghT@sUNXqz_G>?2M8l8cIZlq$a+1n6c`DdI}85VPO3v;"
        b"Fkn#-6aj+(%&C3>SahZlecEnd1c#*P6+!S=6a=@!7{p=$k_t|N^GHMvz*STUB3b)DG9Q30T_Jf-B-M~bXUfjBAS#`tOyhKKx>yY7"
        b"lpslFXXjf01x*+t5I<cwLIE9O!a*cA!Ct&)d$JCRiIxJ`^FY!bBgvCMp*Fe-A7~t#z*boQMRK6*^{O_iLvT~Dvq<q$8yZ}ppm4<d"
        b"CsrMcu0z3jVh~wyU`@4qWrDrl)K2$gKz9$d78NkU*UafT+KXPT(YCxHa4Z92H0>4anTUj77{%~`rhO9OYp>0-U`d?#PjE_GDnNA6"
        b"Ej2mqbOcwrLxlI}{E`SiP-`aw#PXwr{^6q(^O+@FN1s=UxxN(h{Ji6L*YoK8#h7Q;u;e4IomC0%bNwwP^gF4auJLK+Ii7K2TbI&q"
        b"mNL(-cI7?a?fM=!XFhEz#q>)Y4UTrlJ*y#R{3s2TSo%>SG!l1BqbIHT^xbt1JjOC^>`NZ+WuAOo%s>;&Q`WTbkQ>cXWSENwsuWH8"
        b"&`v2}oRh{fi64FVG-(Xt=&dRJC?(L5uUx_BatY^39%Gl()*AF%ZG!x(3Di+(bXyD@Ctsb)Jlhp2ThjEZ?|hb0<hxHh^PV<=53MB4"
        b"Tgh|Ilb#J3<pT4NkEK8wpubl+`dA2*F(nV(!-$N*V+jHMDm7s&>O9-&LzAJrn59oXeU6()s^<$H^i63l&6f3{X9&=5KK$upf3g%k"
        b"6L$?H^sPEjj+IjMt&iMFv&TYpK*@6)Sb$82CO+HO-b?eJLf;vxvzUi(iRmOwPx|n6DWDC$_CNl;g@>&dYU_u{Lm&G9Kd;V1w))7*"
        b"RWaATHgc%!q&9EKlU_<JOb?Yj`jsZTL&qb;&dtKhK6;!5_#&b9j*sn~#fB&a^dS^uOY?O@=(l+jd=nNR6XM#R&%pa3cD?JmI_7_*"
        b"$;*-l{Upg+ZMWAF-@`|D#?e7z6Xbp<&xP8IA^L~TS(>hbK+Go8Co2W?jb-3T*HLI99fsH=r2x5{RX=9+1$=ow1e*wz@gcnKi}RK|"
        b"dC+$*eA*8Im`>b#YXYz@Us})NZ?eGiK6Ebrway?jntS%4-c#=2qan~w_TfVx|2I@uX!>dh>|-e-53vk9)DXyD%u{w|#YIAF*-*b6"
        b"+j&J#nZW|)&POkmJY`@hgFI-eKkYl8r4)YgrEg#Qf<XJ01&p_kzKlDkV><Z^<Lxsxkka3rhi#e<;J;EJ--pCX={5O`@-LSGXZEob"
        b"efXFK&|fG9mL|XR0luwo9J6IcpRdHS>4_{jygsTuZP>IiuL{sjaqnsH9IGstcBmcg%L64A9;fl)XXe2Bd@;-rOgwIk3yy2^p7iYM"
        b"qp#l_B4<i0EI%j<1{8`bmom^&2%eZV|H(JTM`aNN_^hFrUI^~wOD7>XfUis_W#H#DETf8Li*+>f7&8_qt6aa=WaOg|+$S`?nI?a7"
        b"8EltafILl`BZ%pHA<!1^wZVP$b3W!i$jC=nN90!l_Le1H?c?WWiK&-j#*L0wTDz+}?GWb4&-siPSBSmsOOxO+el@EI2hDQ0p3}&}"
        b";_X>5K^7yYeB+sMvMG(GbAj?V#C{6J`Iv{yFRg<4_QBo@0do}Uvxbgyh#qDh^pn*u3iXG4Wu~v3_ZiQc3_d~D+!7zX+Zcd#g!mds"
        b"{+_RVtV(!Z!BZDD1*gUL6a%oBQ0x@~<aVf?L~XR{0BqOw7Xtd5CO_#ljm$5fD8z2^wNYvU@srRzHmb{f{9tj^1?W^3Fa}xjwtQrS"
        b"ppWJ(EH5imo)<i^laN?MDCQHIKjRaRp!ehx-di7lCnxnemjT1Y&uQ?`H#MH}IMj|$qa{~ff0F*dV_u(PZ_#%)55Spy`;nA;5aJ{F"
        b"#)nD-AN5@mkan(hfP7gMxLb>qu>=-fhZhnTZqBmhh$j6lt^y1)PS#}cktl!rwh0iwhs3zD<a7Gi;Awb-k1gTjulQoHS#x=O*L8=;"
        b"(JVQ549Q2ISYq=){DrZw^(7%VQz&-iyS}58z{{>UQ_}r3x2!RPPwPYTKF`YP%VoiVef^qH9IF&ace$AJ)d92w%r8C=y3WBjZ+lhb"
        b">#zVC^UV)+jYDG-X@_}?tFK**={hto*hjt>J#kZ(pj+|%;OV3JuC3PpT6yY;q}+9SZ>vCTDQ?_-*5_o=Z}{3~P2>d@@Ygj*IZyrP"
        b"6U+9I^M#C<V;Yb7*k+}GXS>=QniKAu&(##{IW(SJa`>Z3&#TTTo3qrDNz+X&GTL=C2R;Nxj{B`TBmeu@cWJy4M^m`~J_@l}Li3Dj"
        b"18l7{xfNoI`}%Ug!t*9W?LxYC+s9|{r3sgQE(OjZJy*rD#dMppZkGkv75Hy;6KwXhIZNU{@buBL*pyj(!4TQ$D{JE3Tkz;hA+WtZ"
        b"He^UYeDJ!atXuHK(pf<Nlj4s)m~)7{3|&8vmfw!??IgN`0KQA3Qx`8b^YmeS=-sy-O=!$71lRDzl!_VjeTba(mEmb}t11AKOrw$N"
        b"0KRsOXEB4H6@q6_9Z?^EA;#5f@{x<7wRp1Ty|N}eJ0$lhtzRMZ?PIeR0{PxYE;EOHo&`e>@vT|~;?Y@jV~9_Z#nyNEG9meIr3|za"
        b"x^^gQjVZ?banVqW+(*y3+S)Sao%ujJh$YA`U-=qh&&K^$#j@qDgyKsf_(v%NzcbHgF=p4Aa_OU{@~sc=WW~rsY%0d0wL)u{U#>!&"
        b"|6dBEfh684A~~Ffk;RR7s{ncBOH)2rVF<PtB9D@=XCHl-^XyMPz)xZsc{4<R`ueE8HJDh89gBajXZ|%td@vN|uxCScPc9IP${J61"
        b";clV+fv=5@{}lu11OKb_oTnr@$g^zmJzqbVF?W4V7ZwSgV;s5$I3!Ot3$ErmU+aP2foFRlgWv0GTcp`!RS9ET&%$FzK6wT{HAF(>"
        b"q%SVv8_Nvgk5HdD1cRiwM%G#-A^tEvsx#{MEOBN^k0F?&FAe1bZ1JY-nUeF=m08vpWzhk?_E#hNEf;`YgzO~{qT79QJbe9x>Hxbm"
        b"ly^hzULRZ{OU(<G;o8tON}=|DC}x!QdutZWPYJOplE$|x0E1!<-`W>5$YtbvSKIT<KlWEz1@i*TKmO3vH3lJc-4txm*EVko9fK!t"
        b"H)ZWf8c&xp%BifiUPJU#+I69{k@KJ_VBz{clukn9Dn9;JQ`i26+L8L6W&!hA%;=Ye?)l-<FCW<q34JMKkSlRC(7FjSElV9Gmkjdt"
        b"sYBz~KDs8)+<P^I*tJ<|BfG|=1q+W4WyQktfwE;)_?u0s!IAd->Ofj-ox(Q|FfP9N1tEJVWW|3&e7%rbY9V+pcw*R1sSl79M<`_+"
        b"yDYVGLonm4xPtGV86o{_N}R1Jb&Y-f4IkgicO7CWMlSfqdP8}rsW>ppD4z-}xt2(6puL|Du$@D5wX*7)G`}iKU02%1+6)*pV`1^e"
        b"5PUD~ntIgkrqs9crHiyRPqi6*MPJ##JmiG0eVbM0hwPc-yEZ<w252Z|=lYu`IFzrg*V<#w(y*koHa2I;>x5nSMyTBoH&4}`x+jFL"
        b"LhugeArC@$BxIdtmKs<gdyM(Y_agJlfy{#c#*Llcd%`D2Anv&h8T4GJPu-L_lJEN9kXm<Xb6mxmmc!W8`um}A7#2X^jAe^Aud29o"
        b"+`4jKTPy@m@y%B#2I{C%2AT@3Z`qXnR($=RrtGWL6u-V%6Lg&q{ua8gMChDk!G%~LJ%z{%U%CiguYrGSOn7H~fPN3b?pihxBVZ|X"
        b"kah1fADfW{w%yl1^_}OCyjdSP(CDdGLvuRv#D`^p<CJz?>i}OdYYwV!z7%AXoh*QFv*6SrHg-s@k~kV{7GST_wiN?#N}s)*ScY+<"
        b"HiIuNn{|I(#{99BxVF~>==M?uxsi`K=Tl!aRA+>)c??;*0iO3~vBg9B#4^%}FQy$wD=mm#&$53})*4of_@$vay`esYZw||<h_(65"
        b"PhEih;p^*$_>m!)Q6W&4Wy#<6or_{1Cc#*IP4ZA*Bumai79Szc!jDyz7rClz;1JB3W#Fe(ja_B6)k5NQj5RICA!M$7bEZlec{W5J"
        b"h3+rtQ*$FtpNH5}ECbJ{wYLx`C)4C`AwaihspZq$gZ`;+9lAb}<`(1MAP`ga!7bz3;o5(*nZjc88ExWF+2E_Iv(&HleJ=G=TY0uS"
        b"OHGZY*t1#o^}w-b-*q*i^BSTbvdG=0<Q<0aB|e&G#3FrZpYHKlWd0a+5;jrDfVIYrbv5&gNBPL@rr0T=HXX*mlH@=x17_hPZ)jYy"
        b"J`i{G!AMtyU*W@BKD6G<6O#yeH$K;zH7!S#esA=|@tV4BI8By807i+|80S3a8(4h3@T_=DNIgN<I~!R1dVgO#t`Mj*vgS4U%C@Ba"
        b"1AX<jkG}<;ctuFvKVMy+#l{KU8#|;9VcMFxP#h?${0fynp?f{~?hi=sZRY9wVjM0MJIzubBWqq^R^8!)*@V<ZXUtvSI+wve@bOu)"
        b"+L^94Q*6zZgX2qUxd54$)GnX>CbQC{k1mHm8p@K(9{2wGjJOhG+2W$OziIU&L*n_x4D=hacbD(lm#l4I3H;m?e=^HD3*Yh2nj@9P"
        b"mkOo#5L`#oPD@W)C9B;5%r8#uy1%LkK4D1yNm6~LRT-1aI%lpis0*M;A3o0q@JC2)fUj>HT36NA7Z0`jv)BSzF_%(|F81*slIrXG"
        b";C-RkaTb5YWuy4U)kF3uz`r*->@BT-A%K^&#uT%x-^!Y+<6|o{^W;Te%reU!5Wcc5%bsH_!+3{$58ZD*1PjR`?@CRSSF~?HY*b(W"
        b"GE42kEV{9jL1rY$k3th<UQ+*xEG$-)rcZN3X8P#*Vn+SLQf&XE=ZD}ub)L9uQoE`%(0*%{Ew|R!KhEj{htxYw8mB@AeUipg5P);~"
        b">d`pN+1F3?(KSt}P2ekIvf@T@n2oPrnDewdljx~70M}#85AV)pumyZ&cvj!qmp)st@VH%weoe#Jt65lVF>QTA8sArY_BE+i0?Qy1"
        b"OBwjwmoGwbo{)8jA^x?GT@$izMTpJd%0UQSn;ojRe8(d0`j$=LVaUjvKKkG1-s%9I=R5B{c4KHw6<2;rX#6I0O-_j2-xS#$Di3_)"
        b"7QWZGeyel%$ysA^zWEWpn0(efnzGa~Z)zMO%X+U6tT1cMT-SXxmoy*f|FHl%!@sx6(AK#2<P{E?PkB}iYg+!Gub-C%11hmq7Y9$`"
        b"sX{<Il8&lCKP6<{ZycZ0X5@V!w4JsWV!=~h`tC8rJm$|uU*I7FL+T^>tkrAk8vdj)$uYn9S(aSvko_^U?$eTI*>fsg^*clBCWfvH"
        b"$r`U?0sZt{Ki?F&6%w}#vHjA<0-9*UW?lc{(~l5*jM7{PuAesE%>r~rXg+DyydIzHn+IZ|S^aZg-#ipM3Rx=`QXel%-gqgn4L-Po"
        b"OMhp<T|#OeWx@M=j%ts2PaC6#0N*1N?+D$~A<H_<&>Wzq>~G`aYf_)U$EIj%zFkw~OsHR)6-NreXI$?rvTS}`)_r}F_@@{!exbSS"
        b"N#oRt_!&NWwYG`0;XAKBG*+7ds|cwJnI?}RVE)teYY66@b)O{M-bM%3n>HscGWdw}F9gc^EH;y`?12E?8X{Y=;4WFPSbV-JgKW++"
        b"t|7Hv(`eTR+lgBbR`Aq;A?t{={SsQ|ma*h@Zx~ldnvePnn1v6`wr-*>Nn2;vEWq9jtz8<z<Ane@<nuSH90;)q7>i${;8WA1k)`jS"
        b"8@dm*FP4`@j`+w9UwN5z9c$LTG(z<^3+#W={l0s7``R$RHg%RfuC!|#Q^p@WXfy-^0v2v7WLaBV%E0?9BhO@gRtRl`;KiYFppd-<"
        b"eD%C91`^`qgC}kjf|2<8Y4mg6lP{9qSCcZgunO>~RgnjtHfF7uUyLYCmZaGVz{2BLX|$JAXDLL!gvO<k{Jo^P$T9yqt7-DGDQi+!"
        b"WemdyS8PfxyAc1M#rOar^19$@JBI3XU%WAEZgf*?kuZl399ru?D{h=+&+06DTxO{~8P~UF%&b=mrLj^5IpyMemp`0kPl7DAc?ibQ"
        b"5Qtxf#<N5E9vW-*#T|WZq|kTy_;6Y60u~^LeC0m`(pV_2<{OX1-&?K%TRhMF^9z!2vW5VAJH)mPp&uW*&jrv!RTFK}tiD&)`W9LC"
        b"1n}VxU}1SwKzs#Xeha}LLVa}>K+7z_Hq8g><Rn@tc*^+d0J}EJ8dslto3iFNBrn>9Yx&sVq4VMEBZt-q48<O@(oWo1)H45gVTd1<"
        b"^Wc-X`Z3L!z0X?KJy+@ju$iQNuj6Q;z_R5@_~@^u_{4EXKG1hzEL%>PtJXypT^*_uORI3)vaDgvVpla~Elp_d8$Fi~^ut1I8~VB6"
        b"VRwht6Nea#F-<4sn0qgm(7AD4)68Su>pkf`O<tEW%7IYKp_Jfvhx%}#x%DLvncNht*o8s*___6-d>K+BG$h6rYE!T#(0E!q3q&7="
        b"V634v14CnvA-<9?Eiz)OxG=*wo$ITAL)VP51Yb0Z&6u@DY=7S2Yxv){Py>E@r-8Lc*L(x<ZR<!tip^)%u^;*08T{YT4xsT{{;Xa0"
        b"0@k>@`E8?C=DibY<X>^@&aYkLV#c=SfA{C#2epycb?eC3+6{Jl%W|4uH=6(LMSiD;{(VRO?^k}$Kef^Gllb4uRAT1(T;Qy!et&r@"
        b"`P*=H?UJJz>%sqi!T(L{F8lp|Ifv5Y$Ih#n=Rebx_n{EqHhuIHbH?XrIDgIv^!x4CM(=$Y<o#<cmEULbe=FL`&l|_QX8|Jksl%ZB"
        b"j{a*!uRW}n`Mk?oQ7##IqW%2_^>-iDrcL<g^~gQX$I#SHr^$i2PBr@FM)`~z7S%e(sTZGsU7Ned@CfyN*dWG^MMOR1A;x~Gv+t>f"
        b"bp5-aV6NXIhPEcEzq%db?@0dl7}3^T@|-{Lsl4DWJ%0Ndbl`vq^6!V$Q98LA?B|Jp|5m@9Hkq-W==_0>_dlXOZ-;&p{Lz{JJL-gJ"
        b"Tf2(3p?9s(BigSkNHL=`V`%&ZblpI7UO!v>>$O)s`+^V6N9ex$)|S^?#Xq+J$<O%Ml=IsdX81<)C7zpe@2_H;$ISIGe*O82?Y^Hg"
        b"FiIqAlkb=4_fuKR|DA>CQXfb0f6LV8aS601=;~cgNPW?7PjRB^+%7t%UC=nr{z1wS+>d&PqQh<a@&VJ&)73p<iVx-g*5s#NQ0I1t"
        b";ek{6oF4p^o5n}-#%+Xt8-sY_ctVG9e6j|i6FrXN^K%_!+c%#F><HD*v$xDwuIoLbhHcg{$6n)~H*-9HUM|P3ZD$7Pw49r6#rOZ9"
        b"w%@Kk_uq-JGg>e<O3>Vf^0#xl7s@iAB1atW#m^t?=>O}rQrFOStj%@iF8uGTM&@-09d-W7Vwtx$Zei<{F){bt$%nLkfBE?i(I1sm"
        b"`h24lqT>C%-;}=zT{+*;H_`tK^G28IL-6%B!p_K>-|trEri-?scI=Gq{ns{j8*k_1v+POpeenRswk;Zcy%~T0(9u<FNK79uMV~J^"
        b"79z4jA3yVdH<Eh~*^MRI8Y3Nr-TsgNdnI9>K8~S}i^%i!_p`TV<uTT6ZjIjAh1141E2Q%3HNk$*LyFbUP~ZPifA<>h?u+<4{jzG-"
        b"n}6<}i_)Xe^Ydc*v@QSF(~;zGHh<2L1UqOK^q%$A{m*`6<SITEtAz@qksTtsvM$z5WFC?Z@%+yO|4nh97ks{Rg6(k6$O3!Qq4zJ#"
        b"+5OeBXqv_yo&amixp~RnKx5OkVC2^&4m#0vaC1@8toZzm;vswp5%okj`?oJqy9SW!$9Gix;^_05$foV|vVG1aTY4@spM^bjjIuLZ"
        b"^XJSG{XI#3zY5)R-E`%vaU<k%Vaw%BTL;m$PN-r%z>LWjLblwKtMpsjq+6)_&)}!t<Z|Soby(SE?ZyYV1(HjG7W7aJQ**yRdf$YE"
        b"zUF(&zh7~A{RwZ=2MP3Emg{8kZy$aSo(uh1@LH>!%?CSwY(C!-<6Q2D-uvPodA2@k%O@S==dt|X27>3%eTxRV<-&k9?B8ERw9x(l"
        b"Ip*hA$?MNmzaK1Qh??_BN?tuZrBJqUu)lC`bK7=nf#y`uifjD-=KtQrbd1{bRF&*oYwn;-%1gUb_<PoK_&ZMLeYydp9NCi0lNkSZ"
        b"SBs9T=HCf?zR%>(UX1u;MT6mK(Z?ag23cKQ`^8`K@6pKCUr+^Xzuq!~^ElL&Baj?fA?6-^U*w=IZKs^o$NbiozxM$}P+O(NC2~?8"
        b";^W`dl1|EVdV=Hw{oaioG_L1S@X1-+mKalS-o2yaoew6+SMi*6`P_bkY`jV6Ja^IA`+Ts^<#REfe|}E={wVepgq=%@r>@R*rZ5A3"
        b"LwweQ*v)gBahn~{Ro{VjyGp3tU9Ziv|E!4mAR8-R{mOQ3d!vH2@Mo>Z$3FLDb=h9JfPbF_(*I~S%#8mJ+Zo$s1{pUEyDZ`K--=Jt"
        b"6`c2aYx^JdL*Na2ukIf2|Ej-Narr)oKj&-Z50>R9f5u;&sJ~LOpkp1d33qZ?ifD3w^1MMcQTt0ApQyGU^ck?-$=r<L^KkDq(r39`"
        b"{kAu`|1kB=zU23F4pX{n3;FjQa(<Gd&yxjq$o-b>!L|$Z(QSBL?7Rt|=0$#LF`=E+__H?T|DNTtZS-^T1pYYremj%8sU!OB;aahd"
        b"ILD@HY(?2i!k?U_AcR->Ty56Le%4Gr_7nTmSp2zB3ja3_aqFxbiR~fu=#7`kN!TfGbfRF9M|pRTLG<>=f;y+IQMM5h+9G@xVU~S4"
        b"m$5%rXHJ{_U@&;tKW+JV&rjC7ala2jH2emV+Z*mGPiWX|Ylm;W4)5z$C&~`*&fB@88pEw)>}&k_v?UVv((cZlgJg#UrgH(gU+B!S"
        b"Et#du_1_;fj)WHS3V-1SH9p;mA>Et!le2lh4ghI4&0ZvF=6+<CpH^qyIgr|zYV0PU1qitB=W{vQMd|-<4~>rBluPTZern9+*JASc"
        b"mFJ~%bWXb`_$O;7(1N!8en;oG(0UQf^_TXIK3mJ#QCwJFtghwe0Q-6(kv}!bzT_12eHg$0gbDIt&uV?wXmmQhZ-dwKY!^Q02+m_Q"
        b"^)}Wlc<pSE{(Dz7i8qsWyjV0C%t>6qtk*)mL&(S#L{6VyF!H%9GsnjB*Zb>$Wm{<+|0n))OU?qP5Fe`foLaWyZ}n`O-K*IRr$om}"
        b"+Z_eo$Jt7`2pjH_7*TuK;YHRLY^=N|dS@FHJo(^#d18)Ze#Y|gS*h+jF(2<UmN6Y|e{q^WojYdz=h)ZvC4C-E+P;qx)^ino%~1B}"
        b"-&e}^JpG5c_Ch3Ys|cobCZD$vs;y6GTwU~8P17Ny{THccU0pAqp)sT<xUPAYxACch#BR!1d$r_saa|{H^Hb9CvbwjI<J{&6yjs?O"
        b"yT_lubuX^Zg`cXvuba28dstx1NS+)NL$~{PlsY*{f82Jk{JS*fI-w4x)g;@v__M}cg%0|apW3{uWISx|JxF9!D|C*=gEpNd{gQce"
        b"3hXt`$omQ2<wpM60-IC!tvlDm4yKX&ZzbP1fv7GPWBF5cdjGEB{4;qjFipCz^mpIWQ_<j|NalQ66SZIZk?&pF#n02zBo;VUV=tUG"
        b")}b*k^to-{BHNoA7(21(b!FQKy>m~(!`R=NqMCDKty^BqZ-acUmbT8>lSN}dWx1xlFD2(D4Q1?qLjRQHZyIO4!-Yk5t6_ao_;d(*"
        b"ertiX7L6ZX#!cs$ew2MvMeq6H#fqK0c^mou3n5-l=ora&B!0SfZ#nlP2o_nU{~B9YYkj;UvhVLf^D_L(sxn@9bAyx-_~^xd8}^>`"
        b"HOGLQbK#F)#v68y2mgw9^;4KdZ*}f6{{0k!)BLN-+<O`yqO-flKTrEDxPJoI_z->HLG|zKyusTn8dE;oV<$GqK#!p7b~e9v;m>##"
        b";^P*YMn0Y<e?ws;_5=UCbj|p&DaWPwI1Fn@w#`58T#VRw)A+NmI7HeFAE^F)i)_<l(f#Wa9rWZa(fC&n6mM8_pxvI<Yst?iA$fgH"
        b"jik$I2fF<taa_K&jNwgk$aBlq6?&A<{Yi?xN47|g73t#+-tWB=bcpc3J}2{pWuZRK=wxGPU*3~EA8&Vt3J$fJvXQ<m7@8D5X*GJ!"
        b"GW0BQ>(?lz-i{lmrxfk?eWd1VnUeGO=Zs(YXu)7P8@(R&zgBO>BDDFg@Q-Wa`-2ah3UQ#4aZ5=oK^!M2n|mf_s`_E}9POgx00QIq"
        b"RgTrEyj`<M?BrEPECbKGmhVUMN332O-)7)4^hIGCwvXx$SD)`fa<o6<*IPHV+ml3lW%)ndd_JhJ+sNL4e1C{P>X!Cyc_94TvsTLI"
        b"oZ}bTWb1RLoPK2V_c>e<H1IheIX?d0_xQgSo0~QW+5Ds9I*liETr=A4GJU*JD95kqIE^4fa{4ZE5-<No67<W;7klS)PEU$97Lw=V"
        b"w4ck>Z_l?i*l!YkShjD7KQis}qB91L@do^Rqq_giggH2X^Y7g%c354Iw09(-ADut2kNSHjmv=WPXP}cKRysdn6UN;gzx7jgm~uDS"
        b"V|?syLVX$RK}%0H1NKWB)9yMoCzSVBC_ViJGkRpIde2izR=vAHHS2%AO#u5l-Z_OE_HAlyyM3;b=~tsMTrDRth%*;)JB!TQ*;VE}"
        b"Tknvs^!c9d@qJws<EK6*?5rwVu8P>pw&c38drMr1q1c!>UZ{=7?c(Iz11Rpb8!2A3f4>}SrRd`ulFu`W(9Lk}<n9Z0PQgAyZHIcy"
        b"6obPE|MFt>yzNkoWfKRzX`J<2{%_&nVgwVe<Rq&8i?P{oVQqxRZg7l2ue^+1Qy=Xm-oO_}*?ygV*1x}y&+f(hq5Y;84v#)ti|9>r"
        b"wmsdQE62lByyzwsL|yShu7WKvG8UgUi?*S@;KpC^@lK2$`IP@F4Nmue@jatD<*oCb(e*+;ZLGlL!<GDT$+&k9fikU9UF_<^B*ea("
        b"k@ih!Zgj|T==Xmd?>%@!sh_c*IObXVozqEfz=Rm*t9Od8F&_1$$8&|)@m&-3UqER~R058OH$Bo@x&u&^{H~LUexqvmdlV}jt>u3~"
        b"V%3i;9VYS=_TtZ37d=bIIocPZK6J6WJ1^@H#H$-5;4&4xR%LQ}>2V<fp1xM{<PC_%mGtvE5X|mH-;JLIjd6MR*ZS!`WCa6A&?ox("
        b"vs8O9E^<bl8&@h{*9Mpf|6>?_1)7f|cQV&MU-WM)J+`{STss2Y_cu2Vo_L1aM-y#=5_xVti5+mT<GHz;{l=QMQOLHxIgL%_?|DK6"
        b"7%t`vB+OGC$L*HzoR^2n?;mk`+2eL@1FPW7p{oO{uanp5IO(=XehvkhN4e8Tsn^d$^wUY{+WpA;HmZ|EHJ`NQNPh2e=>Go}-8?Ct"
        b"A>>c}``l;dW4e!`(LvP)SA9eAJGMDnLD(EG<3f3G4}+zhoJ*JOE}Be>-Hb*)@<UAKE0+8Fq+vdhlQ1YR@ivin*ALCXb`26I!|xJ)"
        b"*4o!su?rU4@A``O;fA5nj(pKB$G+eXA3Q|PgFZT=w!IcZe>KPDQt4CpyUmph{A!MU{o+oxo}Q}a{WT<e4(=u~AN^dxPY3AO%S}=b"
        b"{(M9gtDeSr58Zb_d!uLmuXz+>?5vt{&Q<Z?!)ZSh%X0qq6ngpWg*tW+848?7y?lRLhh6oEZ0N055KO1h#El<NKc8FIV8!{w(bb{v"
        b"KPN%xgA^?tpMcwZjxgx@7Uuj6$F&-F+qM(YL43|cD0!CZ|2LP&Jm8(w_xDu-fwnysof1_nEjjH?-!JNWzoc-GTS!~xqOrbCj2mk2"
        b"gAQKRan}VT;qevT|HTT^TtNCPXntSvoMxR3?TPDF-W7e>RNlSQgg#O?&+FtKe?6YNpnIR>zVu0Ic;+FSL)_Ezdy^kC4n3=rBl&=&"
        b"7_(y$fW4?rKJyGR+&X4dIM_CrgbCMTN5*EVuD+w%*U-_X!99rWcYw}c*r{m6Zt)o0-J&Y;oA6U}U5#B8cL?8PM7OA{{Y&$@SR=*f"
        b"XI*vf7-a+POMJU}1(ffmrsy9|EL-jbk#-3ix#wNd-za0-EZuL=d6i;4(fM21{Xd(m1ruo?PmA$hM~;a|%^o`^Do=$kv_pgZ{m7dP"
        b"_Dbd3d8K6g;b%U8TY<!O_3xKFlx}~F>kpAO3BOaXfq8<<gU7fm*-qKW9a%It=|@g0uzs-;=ef^?2j=a*i+OB|#OU=oX@9I6(@q^@"
        b"{f!Hr<5Z61HN>~U#{zCVo}i}v0M6tGt}gGnFK^pVg->#2JDrZfS&ARVRhyX7KZwW9L@}iS{Pzv2lkv&rry}{tufMu=O<9f!`E!Zl"
        b"wU#J{bO&T$T(@67GUuDMw((@0PhInXF;1Iv`Sa0I7JMAcjV%F{?||Mnnai1XuQu)bK{aVOp+f;L-9KOEbbOpQIT>+24@2$0e@s1l"
        b"X{3Grhl>qOJN=@L@iyQiO0H;`aR;KoH3RI&Mr1n)EcQHR^m^QUPgJ<oJ_wWjR2eXHxLvSPCAa_lR23UtwC!;1dhNhz_7jYQaT)Nk"
        b"@{w0xOXj9Of1Ft-mruw~owO|8@9qokacIuRtLu5i3Klhz8$o%sfNth&doIt|%{=20E+A%bGi=KRMv44X=N|9;G4eOMtl<sSrXN+j"
        b"Lzq}omEc)j8BQM{o3za5O3CiLriy2x=S_Ctg0ACbr1!dW(fv{0tUu6kT;VcyYqaz0C-M8L?g7@B;1dP35Vt#_m)UjZ`>qN8q4;-j"
        b"3z@%H)+I%Wx0bOsm2>fTXJE~_1N)~E1OgZMEy>3x(>-53TiAL>a1nC7(s!G+x9LQ;X$9h?&54bC7<pGsA)e1BwqfiZPS>|_KK`Bf"
        b"iTjN(_q|2$D@u%O8X2pB9`fxOHGVx5Hg!x#nMYQ};<(>@8(Ew(i$!r6SATRIe=BtUR)_tn)2mi*G%~!LPs7Lez1yWe7Ut%Bb?><;"
        b"@5Sy&Uq?H&KHgdJRQCqC_HXO8rT!77y3V`CcAtLl>z6WT-jl0MdknGtdwk6T{+>fNHui@0OOEICc9+VF*K@7&9hR$mKT@=Jch2@H"
        b"#W{f&-&`<#Kb&8CNpHIif|eIlyYn-}dtcJnT8!OM9@}<C!0Nn@iDVqw^Gi-ubiCw6_jqafGrBH*97m?m@JC?#L-^i7{JDFfXCCX~"
        b"|8`P8;bV|PpIt=&y)WCkabMS3*+Z@~bA3n(|G4aKK?m=vb8j40Q}&mIK7EfX#nDQ*Ykog+U>!RX8Fr7fjjo9n$6kDHo>uw8>lLK$"
        b"wACHetleVwIRAlgw=#yn^_pHs_fk>j>)^FCyKb5*+fB{7MsbL}6wUrZPA#vs`FGnp`MAgE^2XJ2Wnc0#?r6@vCC4^UcJ~En9LJ^5"
        b"&PnLmubu3^=1C>YdiMdg#e>HFe6!Zzyc$Qr{(y*)|A*w=iGPnOL$$Yh)GHnA_X!+uYs4Gta{IOhqPeT@uI;8FA#+<@FY{_<wKYEX"
        b"SWmgNjr#6_z5mJ?-|s}O5C7zCdb?g?UH9!L$Nx%Zug#j=lKUKQ0xLB{X?=;39sQ9Goy-}wVZ3SA_AzbUeq^rl{r|w0`3n$TU43*;"
        b"+HHzf_itzW3HZ5R9c}-%y}~3v&)I9e+g&dw<Dn`uw+#;cCTQULJ>|Ikwv}6FX-wnC`)xu$70vfW@7I)lT5%}2pM9vnp}*DdOWP})"
        b"2tDJ!T(QjL=f$#*S*ZQ`Sxdxx@%bCV&o6zO>%V?nPxC&{Y$NGVtka^jMUOW){q`MM<HUlo3>9p&2Y>HHHOV}=D~c&-z1SO!FMaPF"
        b"Id<cB-0$Rc)u$7u!v;J4-9`Pqr6x+-UD0*3|Bw@Q1Gw$X^_7m?6v?BLtBkDI*PS>`8oHgiAU)<-+a6z<z-PzC^nZTm_<Mvsq4VON"
        b"cbwN)Uuj;UVu$MUSG0`UME%z>IK$_S)#YooocM>V3&-mm1b+*-bPc30$B|gjhmW}fZAX&1dckqc&|w76T?&>zNyn$(&hqc>Do!9i"
        b"KR(XBW(HZmtL?bgaGt69`zdPr&0`g=g>3Rks^eE6d$V`Xc-#JP)rR7pIaa%WuHrv+MRss=kh#|M8HaVW+jed)+27X3Ovi7>AQ`nC"
        b"!a2A4)(k>Jb<_^gYi390;^RcZB)k@#-}-eoeIKjt`4H@W3Hc;yCtP}Wo_)&4wSK6~0}%(#ySlhpyzD4-$wgun;$1K1?6q00_UpX#"
        b"zBLBpq&&Kj<Noh@<}H6#ub<TGTHjk-jI8r3%hHYND)V&3PbQ9_m(H9H_Id|>oY>Z^;The|^!J03Y1jFL7jf>&Zp`2eG;c`Qrlsv|"
        b"=M%4Ievb1+n@w`;3qE-oQ+Nk0*xXjlBO~wIALWqVc64+swq?fWxkcGEuO#?+vp6rWw$N_pdM~@@_p5d5BfrgfRQk(W7KwQG*R4&="
        b"PG5`HbiS{!ue)oc&wOLv{k{#+8lShT({Z(<xZyn;<&%7<=;x!mYRd1q0=?%Lbl>+V)`H)0y83%lPWlKM6I!ff)%!}XZmE0&15C?5"
        b"n>}IHZEuX|c3@1r?K~w5?^AWzF2%N=!zL2?YYp|g7~d7s@@2c?1EPn&-c1g~h*>h1vP;RxQvLpgG5HRod0!vkLiNFfT#r}VMR`LU"
        b"#X4g{&_m>Itft1XdFL8-G%C0>Lg8XHx0;S@L!ib1j`><d^7n-fKdM8%ygs;M6LCUlY-9U*|0thq5AJY&o0l~?W-2|oW#3$-51pPh"
        b"pS8Z84#s!U`8a#2wjP&v`=JY_n>gL6j&bj{ah=tVBOK#5W;H2ehN8Ltg@5_0+F(ZODTjY3;jK#`8K=g-@0K&XanQlQj%qD2GVBkE"
        b"9GcBl{jirB8LR!k$O&ABZ>tYvuDHe~uZw|?Pe8xxH9LbKK95c3Pz#zFlY(pc;Pa#T1g2dh<m{0OH`i`{N5Xf7|1#E|%<qr<v4@a;"
        b"H!tPb5to?nE0>sd3U^?q<`TcheWpI;=Z-ekts{A9+};i><dl3_C(m_^#}cH&dO2*Qy_7S)gxIyyQNOlC*jH~f2FG@g>!H^jYvSbk"
        b"xoeT{FZHdi=yIHret}9b6mg+3YAgol-SaAPmsh@3%|`Hk>{+t=@(wpPM$N8f2P+zFzIQHy?cdu~w)1XXvq9TK{L&L0iE>jNb{+Ng"
        b"G`=kGB9RBZxe_K*)V==_x#b9VT77MMJ?`}+KHZhjoyg&BG0oVT2X(d2U+#ftA6s3BjKw|)ytFOC49fXnYnpStR<C89cQ-_^avLer"
        b"9!APx8!qy;IMwdR<e}zyWBJ(hAv*BCc^0Vyf@xrMl|27}>WWwgc*?pqKstPkx$jxeSmvH;{2yhqzROW(6k^-(^5R@2o|K;(RpMR1"
        b"*vR6zZeMVYu}&fWO4&ifI#gF;D~I-o=4V%M7$rBqRF4(>zL9FiHRv5XD4$`R!nm|=_!g;ydj*lhB5zdG4iU85hMZeiWqgkRy=vo1"
        b"dvTh+?QF2>TIu!K^+(h?<@6UQm-jG{Ke(mD2}hD^8&7x7oBp|5Rn%t@EZ70zhGN42@oXJpZ!uEl;ppp!lf3Gl&Eox`54cX;wbo6i"
        b"*J+#hq<pHr%Ao>6dY#JczXSV}v(`Bm8AaQ3QPH^$WOk=0ZGBAM^R!wl`%iT`AK;Rq+C~w$fyT`Q9(3=&pp2RSzFMA50cnf$Lw)*$"
        b"+hQHQEL3ckwom8TgnP|6JdfTX=3{h%9v{N5?TCs43RmDL6lWig?zx{lW4kIj?|AMmIS1H1d|1D7*uM9v*PNyPKHivaXB<V&3mo)b"
        b"a=o@|AI%vXQykAKo^8Pu`f$`9QM+Uzs&lyYP4PC)PCZR6pM7KEBXKmS<3S?l?JO|uKMmXDd1Jp{tQ_J-E+0Fi8g4@5PvK+s-LzsQ"
        b"4mQETGdM;ja9WY8cp4I)V`KPaaR)mui`G%tKWEz=!qz`+{i;MdUmwNtwufZgAJ<wIc?OqskZUbnabz8zFFqJGgs(-#LFX&ExyHsO"
        b"4*Um1bEI=37P?XTTnan+UkZHPO37@I6Y?vL(J>Qye_YuQE2!>5?`gr+>eG{piQ}lBt?h{8_`CPvFP=lX{|9%fUselp{`Hd~_Ui~A"
        b"&QUV=0^XNCDhP2{qvZ3c<lTc~#-ty@=yV+THgyTE&ortrKE^m?XE#PT!_oH-y3|CTaoPOZO5A0OD*4`*TFZNIC~d>l?dM^7688+t"
        b"`T0H9C>>v^yR(e3FYE0*CLs$&y_23pa?Tpe8kd`l@-Q$i__OMd@QKH@kohgA^S=E{`R-#`eEyck05|L|*CvbhoZUj^*x}fV#uT57"
        b";rISIqto?q;GX8%b9+mjB7ApUm;BbE9h-IW5_cKc;|;Rr^`0oGCQ?Fs{a$C`^Oc-?VM|;s|L(}*acBMcB*lCqk-aYFWPt+*dKaW^"
        b"GlSS)D>#45D;nJxcN|@pthWU2crmtp9C5d$g{VFmh{Wpq+uHrTEkRBcQNCUu(k{9_?YQSi90uc3+;-h(8>raWBE@-x5)6Gixa;9*"
        b"tWCG|giU2^;V#k+o%g-f?a_gKRpn9YTF-*M_Fp4c&M#iVAN#PjR}?<kiwhp{{JIaK`1lcB<@@^bn-)OSk6ah!Lso1t1px1QmlT*c"
        b"5cxX$%_8elh|c%uDiaUurDWz9E?7i7R^uwi^UuR>$|vfW2Rho{_i<e7+GF5`m}fr4WS-a?%=j>3p08GYKaPJ9^?wBn`5V|ZgJUtv"
        b"dvlRkmG4oBo7c&CdP>drdE~n8N@wV`r9IU6>UAZnS4Zu_UtZ+=#vP_77FSpNv+WkxyrcPbJohP1S4lbZi;~fw|Bqq1&r|{W&$<{t"
        b"eiUhAtH~&C!-ebNEzFuMk&A)X$_cz;zkK|d9NWVF?Gvt3mNb_>&WQ~s=V}wj{maqkaR{I6hZO5uG4vs5^)K|jv4gFvXx@{~E9$I@"
        b"j&0z0?$HCI^ZmA}t?^h(J4gIOZou9`cvI{xbAiIgy2r@)7VDW<a1SEaUqIN%vt01+fSiHXYHgopEA(896FrT1{C}K0PEd3Ar?B-l"
        b"0VfZO&kq%CjGZ34J7{1`0?+mT(EhGt`A^5_oPGq$68Sqf^LL)DF#a1kUp;&R*D1fnE45ZNcHY0MZTh!oTQOE}JgTrSROG6T?|rL)"
        b"nszaKfbk5mrts{x20y!J{p7f*{@ha4QW37)&yLum@C7bL-D!sSMc7L>?c&C-e^>Ol0jG-tRIc^OD{~e3Cvg44Yb2idT!}^S*rJN5"
        b"Z-M-4&AUQZTp2UIJy1;=JU#~^J9ZTDM+c$YmY3Fd5B3vWVH|&_^2cw3a?JdEkzdZ`(EA-!&Pk1wLpvke2+QeL`905ZJE?Ddy4-(F"
        b"J!3PlbH8We*otE>7MGp7E{k6uD*7(;Ta8MrcoU7qPObg*)Gseqmu2`-)h5@(bsVbNtn;o~tG{PB#zga!$Rm0;Cvm7zG0*)&`76Sn"
        b"J{L{lJjLK5CqdiD<7y<H@ZaUt?Df`mE{Q&lM{xyT9bKk(^ehnz|K%LH{$LjseA|(qzhy032bFE_4b?ctyki^}Of676{sPXoE!A9|"
        b";)-iI+9zn|i@ojNyQ%zm%=@ER6yqJX!tUn;i1$(Hcbp4IW51eq&)&qYWlN9E63#u4H?m4#ehvStX8Sy2UsI#jhwD95#BmF^7mje`"
        b"r3hPh64!e#;X1oTv;MQJvwKQx=hv@{o%sB-GR`}knL0V*_~@*vN<E9d#E;&G>zB*8a$0X~NTjXGdLs0>Bey9YC2-Oi3g5Y7s=5Ea"
        b"N;f}|5Wi?k?Dp=+raAamQ``FDZniI0@dGZlW5{<a8tT7|Y2ZQV9XKCgL+x9WT&%H(7xlH5J(hFQna-=bXnDSZ<I%o~S~p8#>=4)S"
        b"9B;tfwx%B7_+R9+8!n8$?{~+0bq?gOTsBTte#DO`uWi$6sc$=w`vfh&d>UgpB_oA>{8J1MbRe4v2(c&P-w!3&BmKxZoL98PW`<Y<"
        b"=Ar8;>FdQ>t#!%xi4@3tIJ2LKc>Ej`)43VtrCcyo3jFndm6*@Dm^NR}vCp{;`UzJKVy&TOWsLc(t@Pus52nkZ-`hs@B*jL3*3p&s"
        b"fg!P#_pXXwN7vp{pP(Cx!Rf<QgQIqBE-&_p_UF-iSfakK^y`lFIKeNft@k<Pd6yJ@_v+?+PFvaMKIg*kr5323%?x>cGa`FBp;)Al"
        b"`vdrMfd2+6-hRPB_Vs6@&tf~9T}ez#(4$L#;B_1CDBe4W`?PbbNF5|(Cu+>#)x3PBjys5aMCfSO)zP{W)0Up^r%BO$?cXlKaYjd*"
        b"UnohQm_uayDa@{Q>}#8pZAGoy+sM5@ao?X8d3gs$gK)wP#J;DP!~P1m5%=$QOFr?PxQ*9<jXhwS<WlvR-kU=uUPS%ycZ<e05qezY"
        b"!E|qL;si?-Ci%v5MjsT(Jc$^_jgIy%<o$=%2FD+kck``_e@;~P!<UrDQH|k+*VUEt&ktnL{ERrcBW$L(ua=)hU%x^6LgUiHroCSM"
        b"CSr_ha3^|LOM~a>XJcID4>cy^2f5p!^EoG~_Wp^kY0fWEsQ_%Su%TO%8p%q|9ts9moX<aZX{d|HtFd*-bUTC_N?W90<Nr<$rLi}U"
        b"kk`*cHeT=b-FDRsu6*}w6K3l-f&*XVHqMPIhIOL4er|hPA&B**=acx!b}{ekPu@8#pLe!rj>19pvSz(M#V!i7()+@ki<lCpH|uz6"
        b"xxNhl{2J%C<p)RKvxj3&^23!pP~SzYq|;&Y!u7@%BQ%a_O4!Zwc;i-*KCMY~DCDHQvE!&hdB2{ry+K6Q3jV#Wn~VwL`E}KUJ=s%!"
        b"ZnceBi<su;92s-X;RC>VJ<gB6kI&z>Y7NQq+GN@jx~jX9b2yDj*z8Nu#<b5UBm1V9c8hsBj?0VR6@Prs-#cPK13UO}Gx)9Q?Y(aA"
        b"kLmxbRkj^2_Gj5oUGl^rQ*T%td)6CT>&2a|2fCQ`vU@1q^h=ejrKIC-y0+OoZg1U4YFlf%6D0zE=63M29i)ysAz@ziIz3&>ai<u+"
        b"0L!;u9XX_<56i{kYxuZtmib-K`f=UNoC*8$R+rDOX&==vpVQvtyi8+u{fg~Bm+{`~c;ElSd3Yz)-ph$^pF~@o(L8Bgb?RVqe%vz>"
        b"?-Mxt=UbXJha&Fur7CuGaIM5>_fpR~jkl{ywXA2NpVOdp#SM8kJ#E4#=<v<r$MZF=a3AJ$w8e;`v;K)NP5L9;S|0-U*_Dsyiw{bJ"
        b"LhSD{ug2a>x9n#hZx~DG&AhLCnfVWxL0V1sk+g4*qTJhY1wTKfi^MNCRP_$GQ+;mcpr->H-1D+>+Zu}&h269S%@y6-ZLp^vn_i0k"
        b"-tv-Kwnw#1{~9}MHp~d!SqXXiN5|m|F&M<c1YLf%V_)oZ)Vt@ZF&(9VeqkGqK{T}%r;&vTYZs^T?hFIl7Ziuc9Z=-~*<MOs{hmYh"
        b"jH>N@e>A^*aJAI86RM1^r^o-gf~7C@u^Ynm_gC-!QQ5t}G?Ou8jRikW#!=TnJrMccbt<7v<Wp5AU_avX5h^~_(X-CxhrE9a`563%"
        b"kL_#RUlGd&+wy<!wUtEqwZda_+@|`znVl1(V{!{rK_amRU4$Woy^ia?{x(TIOZ#;K`&f^(L*(*as0<lh!&%gyd`96ReRi??yD#x`"
        b"g^YF8Q{34RbDGG^+BSWNeQ)1HL8RHFR>-CzF$c-L1>AUVo|AZw$l2N`W}k+g5cVbX^DfNfA9rdIZLb&`nzO7;{CkN3)P0g{x8R%O"
        b"rbyZJl%qh#L#TGj^cXtm=fE|^F<iA}_h+gtyie=h6{M}AhKIoW&V9{3u?DB9?;Q1g_Q5sw)!$MxlN&0oPufqI%A&2+=WWpX%1s`U"
        b"^rmq!QObF$lG!iJHTG+oFXxI!&Tkg=?T2=dGGsLre;r(a$g`J#y(fr8kDc7IUguO?HLQkh&il|x*&nZ>&9jd|SV-rDJ`{VKm$%r_"
        b"eos&JchL4#R=Y=bGuND;7Fe7)y~e_flg5vp8+=lZJ*s5g$7n2ax%hVfKro|+XGNbYZ1TmYMT1cy)pJQ}BY$rp=X=Jq74ya4sBI1J"
        b"NkMzBqsWJT$7M(si*odLsD7Tt|4y%qzE704dTvy-4JUCY{JdrI<szn~W9=$sr))>K#{Lk*|9?_`J&Mczt_Y9X4$Aut9fam$Fv<@d"
        b"u6{pV{oP@vjTPuN3)rtU8Ga$x7puL77xDr9!a@5uPXOa{zuZ+FvE$?9*=1Zwov8@_8g9_l#^^$^kGfu4HXN-LU5};j`};Y!jb9<j"
        b"VEd0YcKH}27f^|^%G$Iax2tBG@Ud8ao3t~AAf5O-*nY@7X2&q~IgFFib@`ihvi%v1#r24(vnJ|3ZCV}mfo{JR)m_;VEFWJSt<lR@"
        b"sD78!9s=SS0$06F`MCRWdtzGAV1g$ozQK8^0v}lLTAqEV_Tu_Xz5dE(C^mJP{P7@EjQdnRCwtyplPJf<zDrZVj$K`;{NwVNE;RaZ"
        b"3zi;}DBEWfbIv-<0;~C~52|TP=)JMP7)seL$4DM+Y5be(&NGh1W9Z%eS#oa5UaxXFrg9wUKEV5PJMIha^z~LoYGZA54X%DpZ}MH_"
        b"uLwGQ16`}vf`~n*#9GEP2AJz#LhBoJ8q4j~_MUxM2FKM+qkWx`Gx_ltBYMSgZ&zZ_eDzQC*+<{V?QW2Mrl|ck!ts7>gZ%WTB$Sho"
        b"terSO=531_LAkS|d+x2-BZ{fJ4q?At*21oDesX(vEF|t3TQ{0>vpsyrzw@%cn;?Fm$4AwMUw_=f-Iubhkc)q(i1X;R))<F+TN!<#"
        b"&)C1~aCecd;B#^E*R>U_DvmD7b+?Ic`4nQvyH_@pd8@mUO?t1regt>CwBGhhaQ>0*_H&As@18F6p6GE*%9sm$>{F6EaUOr~;)w-k"
        b"|6UilmfdB}-%F0RX@BfLx#+!g9ZNrMYph0jx*#zJ>T?{dzITeT!}K_b^#d*Q#?Bn3WanHp*PCdW1yMXq#}+6pcUr@K*Fi*XKHA+L"
        b"tInL}@0c0QO}wo-U6!2bunjI&_st|VjPhN$JQuN-d^}EwN`kO$)mqfHc_Y)E@ePIDtc7SyAD465c(k3nA8|Hvl5U7Q?oK#&1h-Qr"
        b"*ZIH8^0(ErJg}jy3zjG_PuO4oi?K(9X?Y6DJ9ySJo+EI;J!1T-137_i9&>K<mUXfHI_GnT-q8E{)tQNSchjnh?}U#B(bp}enfIK~"
        b"()h50+Vc0H1(LIR7}<NLdPV7V|G3tO7`u11geeogv4}0sM6~tlRI{H|c~6%f5{t_HoUiQ3e8%^-y?J5_`{m0|^TVS=Ufo*nLfOX9"
        b"@{8Ih0~99rbQ`-)o2Hp>YfKDy8x=6`bFsouL|y2jjOmsAz0L;v)@^^BJhNlH$y;l+o9z$3P1>e;_u7-CoiKQf<o*g5dMd(GW}<P%"
        b"_DsPMOS%?`L9wn)V23Akk>5pr`im#AO71}%pXz)Jv6e)~F5AQ`$=k@mH)8!oL*DjXe|6lu4{yh1b8I@@OpWu0DKxP>XYXN-`!fuE"
        b"*KWwiWMjq7sy5%6<bIuMbr;Ckpb$yp60jznBUo;W8vBJ{<Ll*|PG;o!4tLpgo^kx_UG=VC(IVB0kj~POOm~obWL@~ETi|P~^?rxG"
        b"`&cbx5;1sTH-E)N&yzE1ENoxfecKW`(Y2(eI^MaA`*DL_&O39KKUN8a4-313|J(IZdr;pXy5zc?^tX>zwEGCMt@l6$sXKY-9f8Y@"
        b"P&Tq&FL?Hg=6YerO-Hfw*^c=Z{vlr1eJ-b;=_<}e@vU)cN-jswxmJPrIA3EB;?<=N{=&95_Urqg=ZbU$0c(nQlvYP$m)Xzhi)7a?"
        b"PjK4c@@KLFp~tp1el9(Z>=qr@HFC^}xwz~&JTEx6Tl<jfv}2Ll>XCbqfuwEqy;N=7HudKD4<IaGe7{r8r>=|e6^X;>>n~Hj)P<b<"
        b"SF1MI`kvFk*}rEd%E|4^=j+8b#)sAGsYfAp6g(o<n`poEfPHf8HiXw}%>M#{$xh!F*oORpca@AB7P9EbrSY`BXY2TL8=;5qZ~?^5"
        b"T`v~h3;vX%+pg7^)?7#J{MUKEPSI-)j>)mhQ805VxmL@O6$-fgx)_aLO*_@yhMf+V4D^p`gW4vY^(4G>#WPUWePx~A&*U9cJH*8)"
        b"<Q?4!SaR!)HEeuL%yIZflD4(KCu);D*U4b~zkHpH8(o0De^(!E+@nm!32$@&O9T6G8-<y8_|65B_b75|ME$ilhZ&uCLN8m${m-FB"
        b"L>-93i?-pjizCN>+)8N+3K(V9weq=}BFtnvPS1a=jJHj{Pw^ixesIcS(;iWeN8lrGfjj3Lg)ho_UFXw{KOAClmmP?m*K0VZllJzt"
        b"=bmE^!b(TG&rPryMk%Lmp29!>EV||AfLHmm)gFMG6D<8GwH8X-UpcOOALc&qm$jxHr>p0F^q8TAvzU9Vo_fM=<GKV#zJLqGPtLEg"
        b")+=p-?6i|T{XZd=1+D1%{qJ2}VB_wts$hRZ&rjax4ew?A`R}#Xo|?_Bl!9QR<+;dSJvdKRf7iKvVy~R@#9rD;1|7=jYRw&`Oz%}~"
        b"$F~R6$h>=T+^pW+p~2=K-KIV$?_oVhKFG7YxfA##Y1{ZUL<jRwzur0n*lvWL&QY5I^jGhlubhPChsw230^6_V=S04c*pK)+CD=ut"
        b"tls|d7lpB3L$JF;QCpvCF!98SPptla+AW^OT{XUhEqO0<@1yjaL;ifmd9P0kd(M`lVx}u;eabtlE3x&h`15Wg`7gpYSf=VBOmooX"
        b"Vzrn<m}+OOW50Jx)Q(3=HYO<C@4KehI%*qkqwfBt+cwv68)0`|hw7)q;c3D@osIOOroaF4$FHMa@pg*;e-Wp})nm?I&7c3Kpn0{9"
        b"Z4F?RJj}r=rr1XnM|^LLX@`jC={>Wr5^}jg`mT$VJ|3$Uz1*)1o#)guPa!n}^pw7e@;CaB@i><7&%XR!9l4OjYwmTu($&eZciF5e"
        b"f(_H7H_E}@qsCzB8d~|h#x0LD&urjWldIMAit)A+_7ZR3eyWW<nS1>ven&Tm(#1vy8=&`ZnKOP*1Z$4LKeddzo}Yh0?{$jgkxmQP"
        b"fzRpdv*YnZZ7zxRb4MzfGoeL&c}-zOcPQNAT4F~ns4~j;vQz3JzKb|S-u{utMf0R-tx+EwayYVk@v#EMX@`x4#5y=aUkm(v5AF**"
        b"*&v@uuV2e?@6$z7lb-hDE>hH@Uka|L>-!2Fto8i#U3hy?uAC?@B61UR>&ZQoh1i+2Tu$&J{^w%OU*{ryHI%&Ttd#LQ8J%BCjsM!n"
        b"H@KsxyFSJnDQPvksPpfNap)p-$hx0_*Zk_^p)S$igzfdIYNx1qQ&Sb42fPk_Uk4uD@6Y&s%O>=U#@{CsT0WQAdp?$RLM}d*CXOpn"
        b"Z8VoG>WY4wi2RxN6wr0}B7<A*t$6z8aV+AG={Qf0tP>yoewDNlgkD-?V{SSRX%2tx<JZgh{*{j0#AQd@agRqRZ>VAYUB!y^dX}S5"
        b"?X1snF0;x3_)8VU*>w%Z-bXUvY~F^at7N^oDN6rd8izIWfAwlSu5s8iVt<}llkNGrXi0UV?W<$sk04A`)U%sVjK;jQ|28<rhSGNO"
        b"_@cpx?taPuIJ<8q`|$iw|CrBA-mZi4a?lSWG<r`f#?D+Qb7spp9y&LtkA3Ywz3u&;F6K11^b<&wzoK4T{}{t$AjySnuO79M>yJ_B"
        b"u>;gxZ&GjQDo!@+kxQ2s!Y=!c$@RYLC0xIw1IJ%Uu=RiaX^*`~CDFOzmny(c>{0&^e^2uc>3U1#d<Y2Xv~LW~QKiOdsFG2`8x5HH"
        b"Dq8o{ORa4d=?{<gFtTfFz3<UpW>5z@?1W8X^wpF$_SpR!<@)OR_(82HUh=J6|JVXO{}o}!)<*k&bB;OVX4FnPE@rIq9nGG{uYl2w"
        b"^m%t~Vq*Day+vg2g)ua6G^tO8*Q1I#slC^X=QYiucD<`DuH4KHT<$fFjNa27eWy7xIHymqU;L8$Eobq63O1|k(<bh}+)?*h_(Yn|"
        b"rl`Nirtr_8MjOWvdTL~~d*9uq>RFeh$R|A)jpW^(mfN!BQeyYLLqyLJ$5lsShu_S1_XCHEa4!GX(-}LaR<4`B2-DDKHLQcmXO25W"
        b"I>JjsB`sQZLBe=myK%bwF4uukzV2l^yYZblT?>)lpHK<!hjE$Jq9uQqqUX^&8k;jt7TpMD{cwL3$Gtrl#sAlGw7sEAu3WDH$1skb"
        b"Q&o`_`>l{NLg0Q=?yq7`Z!YU6t%c;tm9$PW(p!1tS7^6vFFrBH|7_&q!3p+s*(X+Uju|f$BC$wXckw)C?>8v0@wc9r4O$J{_S~IZ"
        b"=zpv0gL3`1iNj9XHbob_=E%R8;)vx4+qp$+S#!H@3nQD?nV)yk3R&7-S?BW58p&g(`-f}0-O2^p`IFuG1v9IpUmfR{_hZR5NIUaE"
        b"|39Tiu&w?ni_X93(@p9=9ee%VQ5QkSHRdTj-WBPoO_bc60L;o&v@j-qPKc!?yG4WZ)0x@7?BN5!sy!@n(GKqk>||8W;tS+3UG_ts"
        b"Jp@sIy&Pjvuj-7({ijacC*!oRvHI;Jb>GHZnLVI#ht7Xo`qN?@MyypEsePaiQ3m5t6(`%jVApB-jSuYHR;VWIj`6bWcqRCnUy_U1"
        b"5=&c}{Y~|p>AJUKy#5beyHkQcT&}4JZo9rOGx_nGA)P&!;P@5X+jG5C8t!ea@n)tTGL;FU27{o}Ek5FWxte{=v-#-rHjjC4Wv?Lq"
        b"@4i!ND|z1Q3{?0Y|FfjZ#QH_P#-g=>byjwp3&WVVy7BK`Q%2SI5XDfhQNFfbyL?SS))Er(QJDE{E|wkH5#`_>?-;W+n?=WP_n7^i"
        b"MEfsPw(y~ZKlC+X&DXOr?)s@7^Zcjk&+~8O+4n;vey|Q#cE57sc~`9OUf=BLQQl{wDmsR5+-W~^lDZbJciJ1-Ft2x&dhnp;1*eU3"
        b"NIT}lHE;Q`iXFDILpNMyl<v!_ST>d4`?>hGrHu*wsr-!zF*L8XI%ogp<NE!jc`u$3vBs82AnsenkHMSI1fF^?@*#FrxWyeg<MTA0"
        b"lCP|n|G#>>mQlqQQuohBc+V%Ccn6X~Y%e2RWXeEkivwxy!AO45=@4>v4b-1AnW3N4b*#gIIc->!>t*zHOTH>rawr6keZYmni){@y"
        b"pzW*j!R>_)_Hf77Hm|c~td<`*##n}KxxRjd^QO>6&+TB(#}}l%=QodzZ;$@&`Ft^Eozk;+_|5;O-&Z;Pusg><DsK-UvRM2R`Q_78"
        b"pi0!&Jr1qqI!X2GNTsVrl6IZdMy-7%?>V-u{rx@O=a2q2a#-Yh&fVFrD_O}~&e?K3PsaMnn}O*vKP@K|%4;vm^+{B`XuN9k(P}uB"
        b"Uo6M#4rYAck({;`^^<!ri>}|QHZ8$*(M7GiWr}a=l;9G+Ax=r?>8QKcH4ZlhV{Z;Zxz(bE;s@wC0uuk)F_o_>dYZ;%VJ{_W@<>J="
        b"isCZe_pM@jYs7018@TEZZW^<%=JwS_P7auDaOl5pH~L4*$x9s1)iPl^SBA$_8@)+=!0Y+5Yi}%A`TFP0u?IlBYrOKqK2hyGfUx&f"
        b"G5fFlS~TOTeV4lB_3V=v9V>?Ufcjh_AMSFAT#wf>XU6aLEoBYk^8B8hEBn$1wUm4Olxdz5^S5eY-MH!I`KuEjd_c97m(^X|0EAd)"
        b"z7t9Y@2mU=9ZFdzf&X87+&E1Fuh;^`S}$|-^&z4+1kSK6x^9Xi9)@ukENcex?(Dm^{o7^<x-yT1o3N|I{s<?MINCY<w{Hvad3v;l"
        b"ZdqTVcp;6sVS8HG(a&(*cdMF)8HY#$yPfOa>uO~EHhO$rE%P?kIw|TC^-y#FR1B^pw#3>%*&l!OW7b~UvlM1^k(hfmg%9N7?eMig"
        b"%KAD4z}-@?$K=pi?sh!KZJv>vR;R9GwsIvuOVK^NtskoQixLg4x<!xjf6I^z6wf~l`3AqBwO!ksZQpx&%<FH7i7nx_Pf~?ZE+3n("
        b"#78T&0XK*~6YE?Z!`QwJw-u2R6u!khYQqK`8>{DYx25taMi86fnDZpfoL?vRrKUB|MU6PIC*L6rMvsX4e|kM+Tuq!!9+A37=*dl$"
        b"9v6P)kXF(9Dlbo|XV3jqEZf`1g1uk%NC#i_;rwypYIZyCQ;UFv8MzD%*2L!WIuUn!UCq~(Z6zPAK)#~5<_yxVJNJ~a>0canY?X+S"
        b"<Rni&A2S9w5ZSZ=vujRO>=wl@=k3YZ4m0wV_WY033opkz9D3n;vgicYD|rl}<9D*74V_fN!wPav*tlPE+8Cw$&NB!-Z-;E^nd)=5"
        b"6npS1WiwoW_Vm$pN_SBWXufOoz7J6hd2LktV}y$D;k{~fY;R4~pI1(b2iE8CQ)9Vq`{G*jOp)Ut_IKZ3$-CtZ_Bfu`PuBRn9*x)C"
        b"s(pHofRnkro}&QD!<GC$i^%>*6v+KnjNYH3?57Qo-zIYRC%WiJ%a)WH>EqVPOT9MFjv>*y>zW^)LUwHhI~;D9Vw}QBFGK2Q9TF=z"
        b"s=c&>8jE(Gf|$GUxhUTEpUF0uu%WPJ{tfK)#b(XZ%V5{3kJBB;lk-RIA2r%=?!Ye&+w|5pZX9TD<#X&we!s6nGIr#W6Ne+)Dii|~"
        b"`$o{3n`^6X=6M?*sWLeYLf?F(X!S>ajj)k=pm^7Y=ougHWWRS0<QFYJs=yXpD!<q3d^R+WVobixN#YRx=bfZ)>+yT~DKh$dPq|NT"
        b"IgZpXTF~k)^8LpPxu3R&T;IQI&gegJ+>fw>pD(cMFkoL);P#idjgDpCGu`<w$09v3`|;%1LH<`L=iN;vd~*e}b2CJ}Egk2gF~*^J"
        b"<2&4>0!Cu5#uJ+P<E8(*r%>5{Zc~u8=E}N_nOu~C+=uURX0dY5V-9-LGX1oV@)h4sU^yqNMB^Vxn}l9CoaoIDm7Lh9wIq^_)|5W{"
        b"Gah{rOSLa30`onzTe<`4hu(jBja+<u<zbW)vEnIX__s!{elFp?r}AgNL-IC`0=X}eFvU+m@1ka&$Waw4Xmhb{4<*VkYV_;#5sH?F"
        b"G;`CY_M6XCVA<3T={a5(6m8k&Iz&1Iu1%J7e2T_?CK-Pbe_Y9*wQ+rPZfG4&z4yiGC<pK0gqYcFxK5qO+a3$$n#xxzjQ3)qGta_U"
        b"1(S7ME91zY^)uIX%T#=CEre@Qd;h9Y?maN|aji;7_yz$ut~|a+s!iSR)w|0zaeKz-2L1Pu<@Ky~Y|%Qu><#xlgVnS3x`BH=SPj?j"
        b"!WjEn#0@<#WiQS=?|T>JYl5;#aJ`D&`+-$Q_P#e|98mDmqXn5qrfa&)am0DQQ;P!6fM{(6p%d4J==gPSZTIsW^jy6><w5033B5W0"
        b"8K~4Rx`ZU)FH^LG^GwBl&+jVWPwanpDCfoNm&fnRDQZLf7vlF`z@KlMDCrX8oOGX)M{>50D)yJSLz!H=OtRON>l~l|sJ|QhC<kLq"
        b"AL$=$3(=V2hYEb(^**V~McwuTRGq|@Y7UN}>mG)M#{;)i^D?<Zv@Woa{hz8rCb@|Tx`ljitz^P=%DFwfwVi*Uk3U8h%9!$u6x$5r"
        b"{ohqVgcjE4KdpVP#D3NVzh`N?d>kSfy+(oh<hv)-uN3(ty6zvAQ^Ev#u#d5?7oqnY#p%9Pb7QLtc&#7TQ8k_1j4p7r17gPLaPs?n"
        b"<x7_FM6~(M-7V#_Csvt!&n@q(FXMu*abdA!NRcgGYV`HFGYk!H-QMgyj^DqS)BDmp<#Uf2X}4X>_rAsW+=&An&+9e=Dr<!4xlK>5"
        b"Vs{e*PnTy9bw@QTi2YqJQaMRGpHUO!1L(55JEH`XOLFn|cP8gPywsf6c||{d9L?XiFcPk>kK=9rRwXN)q6%*P#bw@}{NH?}H$^>~"
        b"4RY!Ih&!+O^g(57>OGyFQ26Dkk4srIROz2LNX@abkI+8;eY+6Mp^l8tVALi-n*U{X{kk8N4xf~d%I0qha*gp_=pGTD5cIyX(e_cr"
        b"Hfod5br<UV&$hMBTIu503(1Xl_`BNYCEkf~c~NgG$93TiGiANlaxN>2?sxw1RAuwON3i5i9N4~k@A-&*E@1`MpUcd3N&eJ5TxRU^"
        b"MUAs=TX{ZfqU)FAa4QR=?43+IGZz~y;m*!xeVnchC(Lz`3-`J5@#{z0&ls9OqdFfE*D4;%?A-Eo2D{rQa-i|PJcsh}x@VDW>+V!{"
        b"D19yJ5d1|jq&%{>ZtY+bt?*TEZU&W_jTkRE?kIzUEL8IR?onpH-F*;tkM}qFWld8Xxh?qfF|MU9mP?3QK64eGeFT5bHbi~=oAk3Q"
        b"nA%p4Gk-Z!_N~^mZOS7$n;Id<Z|Qzc2jp8E{g_dJKk$!dAcM5a4TVbn3O!DC%>9^V^1*eEd&GK<E-`(0dp-AFpjv;wduw!m&)po)"
        b"p|$pKY;;t6*|w|EZz`>w?ale~cBK<vtF?9G$s%upU@7mvB?<FdW$y^P;oFy$t(TKJc~pt(Mg&}G`qW{ftq?}P&g+u4zv4~&7lMdJ"
        b"BHQG;zvMd)h>;`W-;PSZcT{qEs-s4pIL=0Pni$6q(0u*S%}wVQpcu-(m3?)l#uf@P?x1V6R&s~YbH8aVW6nb7{ynkCzEbS`cS3(G"
        b"+coFrJrU~=xlQA#ZOF%<6~a7rMPskch;s<Ga}<G3H>EVM{?dKA;?~*CQSB6aTZnlRF~|!@y^Ssk3)lVG3dsiH;{L(x+Mz!&ux#3%"
        b"=$!WLyWA=3D~aE(z9+^%XT~os*B{~Uy89n9VZ!$R8Trl35f@w9+3nXoS#8I;?$}-SVVT&A=|<DnyNRPu%O0=Tv0l<~RdnvZR=)3{"
        b"jkfG~x|=^fEe?@ad4-~_|1Pkv?}c!czA7&FV_x#pa+S2D<q+1Bu06+eouWJQ$vR!g&d>M@IuAEIpx06e8*5~L#_pSG-@j|g&#xT9"
        b"X|I%b=Pj3MuVBa7`tBfejJCYp&sJ|-P39d=BXU+8|2Xb@dbzZVu0$A>;O8?{KE{l;woRcw>spE*2s@y=Ei=TwNnD@_eR@kbxj$@$"
        b"F8MqjjKVLX%pA5Gc1G{mp}C<CaXioG|K^1F(@h@ZzZLO;g?)NOOm69sDmPlln!TCXi?tF5%$pi(X|$fNmiDr!J3E@i`+ldanXA|i"
        b"!nZhIvG*uthaQ^Hw*y2nxa!|5H9r_Tnc3c*e=Yh)_l$gTWg)iK&}f9IE+az!Z-pl>>SV{=X3TZRJ!Zu0CDv~<^ZDB5_I+Qsm;Nn{"
        b"HH&rb)efIj)Q`HSnW?>?Yo0&PuWiRaAFt^5xxC-rq4=ofG<odm(fe@Bbu-kj$CdGYle+w_l$xfO6J1<YBmIe%r0);#=j^JKBTnNV"
        b"!mmH`&^+5s(L;&cr)v@XrN-^MjpYSBr%KyzfWqH<C|g?RCGLXuJl-7XhRHdzzYkS=daipRdj|Ja=)2B{#__ppi2nJDoF9*T8G5|g"
        b"QSMWAVGkqth0pPCbS;jToWw5^dodi+#rAc?(Jm%ON#y$7i|i1cUrm=(RPp<-Mt#{twc*nRMhNvHwD53i`TUzWPt8+_Cc<`I2`1+0"
        b"YEwJ1esv0(`y*7*;^E|7{nZc+6iQWHf1SeMaV;lZ<9iaPyCd7kyqb|pX3<*43l&hX^>?}QUOhTKgOB?rKqcQ!jNJwU^Od~QjTDal"
        b"rgD5IDWCK$GS}BPm$t01b3WwfzT};INab5yM8@cy_V)Ld&FmU0c;CMh$i1hNF?;(5*^t)62Dk=|_sMN+EZEvFF~-jokjS~~6l3k-"
        b"O9#ZurL(q=+VbL`pwU-XMBCB2M%JaQ&}G4_?bmzN>(8TJW$fjr5H{%0pLZ3c4;-iG{y?8E6LRT@Vp&eo>n9=}+=9I0%lC3@+gd;T"
        b"QlHa!%g<>2@4`O}W+USKqAvG7qxe5Xw}+^4X_j~UM?WO!hcihmZ4+dZ$F*DJ@wVcEqEpc}cD9YNGgedeA)W;mt6S#{%9Ul@qbz<M"
        b">W1k1%_P3FsM@S~xWF@1{`r3PyRIroZ01CC%}b;y1G&R3?C&)auw@}v{*RB*IX4r3Q}JJ6gZMUm+kx}>b%v(~ZJcK~ZM2uNK}Qwj"
        b"J}eqm7j-SR{4H0OZ#o~LYOwV6@&1ogpH=MI4XP@(Y<Ug+g}g0_p5oTFcW%kp<KO2Z^#2{feS}!tn#{>)h+=EvSgk`;hUwVifH|^3"
        b"Pa=LEAHzq&ClN5!D`=m#k*YtlYm7cE=hri{Pm1{d{AB5)eDiX2PYPjEYK(B*)`sDJM0~!h+PiuX>hp=}^Fl}cpu@nHA>!O8c{v{#"
        b"BVE=f&#p#wZ*D+FT<2c?v4n-Z+28O<JyMa`2@?uz@GFqI_a8oPM0nL05B!t1;p{4dO?=$ly=Sss<FHpiyTp2jDa3~w%E$bhDl@)9"
        b"-tC~ypR49$z(o#T{KvM9@$u?G_V2T2`3W5ntN(0aKH^tfYXAh!aI&qmUIG(G)N)YQP5HHCKj(*D_V+hYAmngmgAb~gwi)f$*D>uD"
        b"dVPCE?nAi|tK+I4EQ;b=SMcllsI}L^Cc{hZL>a{%D6jnDHR>1+tqe#Rzn^H_PsOd4<)iXK`<G>3eN;X&&LSsuJf9FiIYUdqT^B@@"
        b"bHDkMc)DJGMuU~7C-Ax>&#Ym$Diw+AAWlO5n83S+tNFQKEyxit@$cZK?TRi@*kKZn&EC;Gq!U?-@W7eT+GESPPxZdKrAyJien{S4"
        b"`#J<+!>1`6<W>**w`$T>OWWlo-nPrParfmga&H?FL+wGvN!Rh&R`qv-_YEISy%5=^HPQA|^FH@%v~6s0ek-M`bnO-zLpV_3wMP-#"
        b"tBV64Pm_y_wR}<ixS<9A%*XyVwIRb4Vv7rTrZIfM&)+D2U952%)Y|RuSNxHC3+w=p>;E=F@s9Q+DdZm1W>K4C$@M0`fUfJG)6ZOs"
        b">wT>~FlWu@##_7V`{Vq=<J3Ov->5x#C+wc9<d42OAkS{dk$f|xXUpq89r1!suP;<|%TK?{&nuNq-IuflW3(gM8Q!Sa!RY&ZGOsj`"
        b"dFNbo9bU_XdN=!Uo*IwlVgEJI9y&z7{o%-)N!s^G9Je2&YBmf9CQ5U*YHjY*`dsW+CsNXSS4HXei4N}PZj|EVh<ZIE(70WpKK}u3"
        b"jQ{a(Y9hInZ!3R7$2a~TTNU4K"
    )
    raw=zlib.decompress(base64.b85decode(compressed))
    assert hashlib.sha256(raw).hexdigest()=="a0d00d0858ce295b50bab22a29b72f91167e367717a40f3197fea11eff6e7659"
    offset=0
    arrays={}
    for name,dtype in zip(("active","stop","g","L"),("?","i1","<i4","<i4")):
        arrays[name]=np.frombuffer(raw,dtype,count=15828,offset=offset).reshape(7914,2)
        offset+=arrays[name].nbytes
    record=dict(identity=mc.identity("primary-checkpoint",[scope,obs["native"]["observed_sha256"]]),
                boundary=843000,arrays={k:mc.array_identity(v) for k,v in arrays.items()})
    np.savez(folder/"primary.npz",record=np.frombuffer(json.dumps(record).encode(),dtype=np.uint8),**arrays)
    return run


def test_definitive_01_prefix(monkeypatch,tmp_path):
    root=tmp_path
    run=fixture(root)
    state = json.loads((run / "state.json").read_bytes())
    attempt = run / state["notebooks"]["701"]["attempts"][-1]["id"]
    cal = json.loads((attempt / "calibration.json").read_bytes())
    obs = json.loads((attempt / "observed.json").read_bytes())
    assert cal["attempt"] == obs["attempt"] == attempt.name
    assert state["approvals"]["701:observed"]["evidence"] == cal
    assert state["approvals"]["701:randomization"]["evidence"] == obs
    envelope = root / next(k for k in cal["files"] if k.endswith("/envelope.json"))
    assert calculate_sha256(envelope) == cal["native"]["envelope_sha256"]
    env = json.loads(envelope.read_bytes())
    directory = envelope.parents[2]
    assert env["execution_identity"] == directory.name
    registered = state["notebooks"]["700"]["result"]["registered"][
        "phase7.700.analysis_metadata"
    ]
    assert calculate_sha256(root / registered["path"]) == registered["sha256"]
    authority = json.loads((root / registered["path"]).read_bytes())
    assert env["authority"] == authority["execution_fingerprint"]
    spec = authority["execution_specification"]
    family = spec["primary_family"]
    programs = [item["program_id"] for item in spec["programs"]]
    perts = family["perturbagen_ids"]
    keys = downstream.family_from_axes(programs, perts, family)
    checkpoint_id = mc.identity(
        "primary-checkpoint", [directory.name, obs["native"]["observed_sha256"]]
    )
    path = directory / "primary.npz"
    before = calculate_sha256(path)
    # The historical counters are an arithmetic oracle only. Never migrate,
    # tag or resume this file as an absolute-connectivity checkpoint.
    fields = {"active", "stop", "g", "L"}
    with pytest.raises(ValueError, match="Incompatible checkpoint identity"):
        mc.read_state(path, checkpoint_id, fields)
    with np.load(path, allow_pickle=False) as archive:
        assert set(archive.files) == fields | {"record"}
        assert archive["record"].dtype == np.uint8 and archive["record"].ndim == 1
        record = json.loads(archive["record"].tobytes())
        assert "statistic" not in record and record["identity"] == checkpoint_id
        boundary = record["boundary"]
        assert type(boundary) is int
        native = {name: archive[name] for name in fields}
        assert record["arrays"] == {k: mc.array_identity(v) for k, v in native.items()}
    # No observed matrix is re-scored. Infer sampled membership from the native prefix.
    eligible = native["active"] | (native["stop"] != 0)
    assert eligible.shape == (len(perts), len(programs))
    assert eligible.size == len(keys)
    h, bmax = env["h"], env["bmax"]
    assert h == spec["sequential_monte_carlo"]["exceedance_target_h"]
    assert bmax == spec["multiplicity"]["final_bmax"]
    scorer = Mock(side_effect=AssertionError("additional scoring"))
    monkeypatch.setattr(mc, "write_state", Mock(side_effect=AssertionError("write")))
    with pytest.raises(ValueError, match="Incompatible checkpoint identity"):
        mc.run_primary(
            scorer,
            np.ones(eligible.shape),
            eligible,
            path=path,
            checkpoint_id=checkpoint_id,
            h=h,
            bmax=bmax,
            interval=1000,
            batch_size=1,
            decision_policy=mc.BY_DECISION_CERTIFIED_V1,
        )
    arrays = {name: value.copy() for name, value in native.items()}
    decision = mc.primary_certificate(boundary, arrays, eligible, h, bmax)
    end = decision["boundary"]
    scorer.assert_not_called()
    assert calculate_sha256(path) == before
    assert boundary == end == 843000
    for name in arrays:
        np.testing.assert_array_equal(native[name], arrays[name])
    decision = mc.primary_certificate(end, arrays, eligible, h, bmax)
    assert decision["decision_complete"] and decision["unfinished"] == 1484
    assert decision["possible"] == decision["guaranteed"] == 2395
    assert decision["unresolved"] == 0
    assert decision["possible_mask"] == decision["guaranteed_mask"]
    # Independently step up in Decimal directly from native counts and times.
    with localcontext() as ctx:
        ctx.prec = 60
        m = len(keys)
        harmonic = sum(Decimal(1) / i for i in range(1, m + 1))
        for endpoint in ("possible", "guaranteed"):
            values = []
            for g, length, code, active in zip(
                *(arrays[k].T.flat for k in ("g", "L", "stop", "active"))
            ):
                if active and endpoint == "guaranteed":
                    value = min(Decimal(1), Decimal(h) / (int(length) + 1))
                elif active or code == 2:
                    value = Decimal(int(g) + 1) / (bmax + 1)
                elif code == 1:
                    value = Decimal(h) / int(length)
                else:
                    value = Decimal(1)
                values.append(value)
            cutoff = max(
                (
                    p
                    for rank, p in enumerate(sorted(values), 1)
                    if p * m * harmonic <= rank * Decimal("0.05")
                ),
                default=0,
            )
            mask = np.array([p <= cutoff for p in values])
            assert mc.array_identity(mask) == decision[endpoint + "_mask"]
    print(before, decision)
