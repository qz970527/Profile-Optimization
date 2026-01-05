#include "stdafx.h"
#include "StripModel.h"

double	e0, e2, e4, e6, e8;		//残余应力系数
double	r0, r2, r4, r6, r8;		//浪形函数
double dEmax;		//最大应变量		IU
double	dSmax;                      //最大应力差	Mpa
double	b_b, bw;            //b_b半板宽，bw半波宽
double b_a2=1,b_a4=0;					//横向温差分布系数
double	b_g=3, b_T=0, eT=-b_T*1.19;        //b_g张应变，单位IU, b_T横向温差，eT温度应变，单位IU

//积分算法
double Romberg(double(*fun)(double),double a,double b,int n)
{
	double precision=1e-6;
	int m=1,k; 
	double h=(b-a)/n,x,temp; 
	double t1,t2,S1,S2,C1,C2,R1,R2; 
	t1=(b-a)/2*(fun(a)+fun(b)); 
	while(1) 
	{ 
		temp=0; 
		for(k=0;k<=n-1;k++) 
		{ 
			x=a+k*h+h/2; 
			temp+=fun(x); 
		} 
		t2=(t1+temp*h)/2; 
		if(fabs(t2-t1)<precision)return t2; 
		S2=t2+(t2-t1)/3.0; 
		if(m==1){t1=t2;S1=S2;h/=2;n*=2;m*=2;continue;} 
		C2=S2+(S2-S1)/15; 
		if(m==2){C1=C2;t1=t2;S1=S2;h/=2;n*=2;m*=2;continue;} 
		R2=C2+(C2-C1)/63; 
		if(m==4){R1=R2;C1=C2;t1=t2;S1=S2;h/=2;n*=2;m*=2;continue;} 
		if(fabs(R2-R1)<precision || n>1e5){/*cout<<"n="<<n<<"   m="<<m<<endl;*/ return R2;} 
		R1=R2;C1=C2;t1=t2;S1=S2;h/=2;n*=2; 
	}
}

//屈曲模型
//前屈曲，求Fe
double func_Fe(double x)	
{return (e0*(1-bw/b_b)+e2*(T2(x)-bw/(3*b_b))+e4*(T4(x)-bw/(5*b_b))+e6*(T6(x)-bw/(7*b_b))+e8*(T8(x)-bw/(9*b_b)))*T2(r0+r2*T2(x)+r4*T4(x)+r6*T6(x)+r8*T8(x));}

//前屈曲，求Fa
double func_Fa(double x)	
{return (b_a2*(T2(x)-bw/(3*b_b))+b_a4*(T4(x)-bw/(5*b_b)))*T2(r0+r2*T2(x)+r4*T4(x)+r6*T6(x)+r8*T8(x));}

//前屈曲，求F1
double func_F1(double x)	
{return T2(r0+r2*T2(x)+r4*T4(x)+r6*T6(x)+r8*T8(x));}

//前屈曲，求F2
double func_F2(double x)	
{
	return T2(2*r2+12*r4*T2(x)+30*r6*T4(x)+56*r8*T6(x));
}

//前屈曲，求F3
double func_F3(double x)	
{return (r0+r2*T2(x)+r4*T4(x)+r6*T6(x)+r8*T8(x))*(2*r2+12*r4*T2(x)+30*r6*T4(x)+56*r8*T6(x));}

//前屈曲，求F4
double func_F4(double x)	
{return T2(2*r2*x+4*r4*x*T2(x)+6*r6*x*T4(x)+8*r8*x*T6(x));}

//后屈曲，求G0
double func_G0(double x)	
{return T2((dEmax*(e0*(1-bw/b_b)+e2*(T2(x)-bw/(3*b_b))+e4*(T4(x)-bw/(5*b_b))+e6*(T6(x)-bw/(7*b_b))+e8*(T8(x)-bw/(9*b_b))))-(b_g+eT*(b_a2*(T2(x)-bw/(3*b_b))+b_a4*(T4(x)-bw/(5*b_b)))));}

//后屈曲，求G1
double func_G1(double x)	
{return (dEmax*(e0*(1-bw/b_b)+e2*(T2(x)-bw/(3*b_b))+e4*(T4(x)-bw/(5*b_b))+e6*(T6(x)-bw/(7*b_b))+e8*(T8(x)-bw/(9*b_b))))-(b_g+eT*(b_a2*(T2(x)-bw/(3*b_b))+b_a4*(T4(x)-bw/(5*b_b))));}

//后屈曲，求G2
double func_G2(double x)	
{return (dEmax*(e0*(1-bw/b_b)+e2*(T2(x)-bw/(3*b_b))+e4*(T4(x)-bw/(5*b_b))+e6*(T6(x)-bw/(7*b_b))+e8*(T8(x)-bw/(9*b_b))))*T2(r0+r2*T2(x)+r4*T4(x)+r6*T6(x)+r8*T8(x));}

//后屈曲，求G3
double func_G3(double x)	
{return T4(r0+r2*T2(x)+r4*T4(x)+r6*T6(x)+r8*T8(x));}

void CStripModel::flatness()
{
	double fx[2*NoPointsY-1];
	for (int j=0; j<2*NoPointsY-1; j++)
		fx[j]=cY[0][j]/stripWidth*2;

	//将计算出的平坦度进行拟合
	int fret=quartic_reg(2*NoPointsY-1, fx, flatOut, &B0, &B2, &B4);
	f2Out = flatOut[NoPointsY - 1]-flatOut[2*NoPointsY-2];	//-(B2+B4);	
	f4Out = -B4/4;
	
	//将出口平坦度转换为凸度
	for (int j=0;j<2*NoPointsY-1;j++)
	{
		t_profileOut[j]=(flatOut[j]*1e-5+1)*thickOut[j];
		t_flatnessOut[j]=0;
	}

	//计算凸度边降
	double dEdge=40e-3;	//边部点位置
	double Gap_C, Gap_E, Gap_Q;
	double Lx;
	int n1, n2;	

	Lx = stripWidth/2 - dEdge;
	for (n1=2*NoPointsY-2; n1>=0; n1--)
	{
		if (cY[NoPointsX-1][n1]<=Lx)
			break;
	}
	n2 = n1 + 1;
	//cout<<cY[NoPointsX-1][n1]*1e3<<" "<<Lx*1e3<<" "<<cY[NoPointsX-1][n2]*1e3<<endl;
	Gap_E = interpolate(	cY[NoPointsX-1][n1],	cY[NoPointsX-1][n2], 
		t_profileOut[n1],	t_profileOut[n2],
		Lx );  
	Gap_C = t_profileOut[NoPointsY - 1];
	t_C2out = Gap_C - Gap_E;

	// 四次凸度：差值最大算法
	Lx = sqrt(2.0)/2*(stripWidth/2 - dEdge);
	for (n1=2*NoPointsY-2; n1>=0; n1--)
	{
		if (cY[NoPointsX-1][n1]<=Lx)
			break;
	}
	n2 = n1 + 1;
	Gap_Q = interpolate(	cY[NoPointsX-1][n1],	cY[NoPointsX-1][n2], 
		t_profileOut[n1],	t_profileOut[n2],
		Lx );  
	t_C4out = Gap_Q - 0.5*(Gap_E + Gap_C);

	//边降
	Lx = stripWidth/2;
	n1 = 2*NoPointsY-2;
	n2 = 2*NoPointsY-1;
	t_EDout=Gap_E-interpolate(	cY[NoPointsX-1][n1],	cY[NoPointsX-1][n2], 
		t_profileOut[n1],	t_profileOut[n2],
		Lx );
	//cout<<"t_C2out="<<t_C2out*1e6<<", t_C4out="<<t_C4out*1e6<<", t_EDout="<<t_EDout*1e6<<endl;
}

void CStripModel::Buckle()
{
	double b_E=youngsModulus, b_u=0.3;         //b_E弹性模量(热轧900度，模量减小)，b_u泊松比
	double	b_h;            //b_h板厚
	double	b_S=0;                      //残余应变差，单位IU
	double	b_limit;						//屈曲应力
	double	lc;                           //屈曲波节lc，单位mm
	//后屈曲，小张力情况下
	double	p1;//应变
	double	p11;//应变IU
	double	lw1; //lw波长，单位mm
	double	rw1;      //rw半波高，单位mm
	double	dw1;       //dw波浪度，单位%
	//后屈曲，大张力情况下
	double	p2;//应变
	double	p22;//应变IU
	double	lw2; //lw波长，单位mm
	double	rw2;      //rw半波高，单位mm
	double	dw2;       //dw波浪度，单位%

	cout<<"*****平坦度分布正则化回归B0+B2*x^2+B4*x^4*****"<<endl;
	cout<<"B0= "<<B0<<endl;
	cout<<"B2= "<<B2<<endl;
	cout<<"B4= "<<B4<<endl;
	cout<<"quadratic flatness f2Out= "<<f2Out<<endl;
	cout<<"quartic flatness f4Out= "<<f4Out<<endl;

	//浪形分类
	Cwave=0;
	if (fabs(f2Out)>fabs(f4Out))	//主要针对四分之一浪
	{
		if (f2Out>=0)	{r0=1; r2=-2.46673; r4=2.02262; r6=-0.645037; r8=0.089152;	Cwave=2;		cout<<"~~~~~~中浪!~~~~~~"<<endl;}	//中浪浪形函数
		else	{r0=0;r2=1;r4=0;r6=0;r8=0;		Cwave=-2;		cout<<"~~~~~~边浪!~~~~~~"<<endl;}	//边浪浪形函数	
	}
	else
	{
		if (f4Out>=0)	{r0=0;r2=9.48148;r4=-28.4444;r6=28.4444;r8=-9.48148;		Cwave=4;		cout<<"~~~~~~四分之一浪!~~~~~~"<<endl;}	//四分之一浪形函数
		else	{r0=1;r2=-9.48148;r4=28.4444;r6=-28.4444;r8=9.48148;		Cwave=-4;		cout<<"~~~~~~中边复合浪!~~~~~~"<<endl;}	//中边复合浪形函数
	}

	//计算屈曲
	b_b=1e3*stripWidth/2; bw=b_b, b_h=thickOutMid*1e3; 
	//应变分布
	e0=B0*1e-5; e2=B2*1e-5; e4=B4*1e-5; e6=0; e8=0;			//e0=0;e2=0.0005491;e4=-0.0005933;e6=0;e8=0;
	double eMin=0, eMax=0;    //确定应力最大差值
	for (int i=0; i<101;i++)
	{
		double x = i/100.0;
		double t=e0+e2*T2(x)+e4*T4(x)+e6*T6(x)+e8*T8(x);
		if (i==0)	
			eMin=eMax=t;
		else
		{
			if (eMin>t)	eMin=t;
			if (eMax<t)	eMax=t;
		}
	}
	double de=eMax-eMin;
	if (de==0) de=100000000;
	e0=e0/de; e2=e2/de; e4=e4/de; e6=e6/de; e8=e8/de;
	//cout<<"de="<<de<<endl;

	//前屈曲，求Fe
	double Fe=Romberg(func_Fe, 0, 1, 100);
	//前屈曲，求Fa
	double Fa=Romberg(func_Fa, 0, 1, 100);
	//前屈曲，求F1
	double F1=Romberg(func_F1, 0, 1, 100);
	//前屈曲，求F2
	double F2=Romberg(func_F2, 0, 1, 100);
	//前屈曲，求F3
	double F3=Romberg(func_F3, 0, 1, 100);
	//前屈曲，求F4
	double F4=Romberg(func_F4, 0, 1, 100);
	cout<<"  Fe="<<Fe<<"  Fa="<<Fa<<"  F1="<<F1<<"  F2="<<F2<<"  F3="<<F3<<"  F4="<<F4<<endl;
	//前屈曲
	b_S=(1/Fe)*(F1*b_g+Fa*eT+T2(b_h/b_b)*(sqrt(F1*F2)-b_u*F3+(1-b_u)*F4)/6/(1-T2(b_u))); //延伸率差b_S，单位IU
	b_limit=b_S*b_E*1e-11;                                          //屈曲应力M，单位MPa
	lc=PI*bw*pow(F1/F2, 0.25);                           //屈曲波节lc，单位mm
	cout<<"  延伸率差IU="<<b_S<<"  屈曲应力MPa="<<b_limit<<"  屈曲波节mm="<<lc<<endl;

	dEmax = de*1e5;
	dSmax=dEmax*b_E*1e-11; 
	if (b_S<dEmax)	
	{cout<<" 发生屈曲变形！   最大延伸率"<<dEmax<<" > 临界延伸率"<<b_S<<endl;}
	else 
	{cout<<" 不屈曲！   最大延伸率"<<dEmax<<" < 临界延伸率"<<b_S<<endl;}

	//后屈曲，求G0
	double G0=Romberg(func_G0, 0, 1, 100);
	//后屈曲，求G1
	double G1=Romberg(func_G1, 0, 1, 100);
	//后屈曲，求G2
	double G2=Romberg(func_G2, 0, 1, 100);
	//后屈曲，求G3
	double G3=Romberg(func_G3, 0, 1, 100);
	cout<<"  G0="<<G0<<"  G1="<<G1<<"  G2="<<G2<<"  G3="<<G3<<endl;

	//后屈曲，小张力情况下
	p1=((G2-F1*G1-T2(b_h/b_b)*(sqrt(F1*F2)-b_u*F3+(1-b_u)*F4)/6/(1-T2(b_u)))/(G3-T2(F1)))*1e-5;//p1应变
	p11=p1*1e5;
	lw1=PI*bw*pow(F1/F2, 0.25); //lw波长，单位mm
	rw1=2*lw1/PI*sqrt(p1);      //rw半波高，单位mm
	dw1=2/PI*sqrt(p1)*100;              //dw波浪度，单位%
	cout<<"小张力:  延伸率差IU="<<p11<<"  波长mm="<<lw1<<"  半波高mm="<<rw1<<"  波浪度%="<<dw1<<endl;

	//后屈曲，大张力情况下
	p2=((G2-T2(b_h/b_b)*(sqrt(F1*F2)-b_u*F3+(1-b_u)*F4)/6/(1-T2(b_u)))/(G3))*1e-5; //p2应变
	p22=p2*1e5;
	lw2=PI*bw*pow(F1/F2, 0.25); //lw波长，单位mm
	rw2=2*lw2/PI*sqrt(p2);      //rw半波高，单位mm
	dw2=2/PI*sqrt(p2)*100;              //dw波浪度，单位%
	cout<<"大张力:  延伸率差IU="<<p22<<"  波长mm="<<lw2<<"  半波高mm="<<rw2<<"  波浪度%="<<dw2<<endl;

	b_dEmax=dEmax;							//最大应变量		IU
	b_dSmax=dSmax*1e6;							//最大应力差	pa
	b_strainLimit=b_S;					//屈曲应变差		IU
	b_stressLimit=b_limit*1e6;					//屈曲应力	pa
	b_dStain=p11;							//延伸率差	IU
	b_waveLenth=lw1*1e-3;					//lw波长	m
	b_waveHeight=rw1*1e-3;					//半波高	m
	b_waveness=dw1;						//波浪度		%
}