// 定义StripModel中的基础函数
#include "stdafx.h"
#include<time.h>
#include "StripModel.h"
//#include <Eigen/Dense>
#include <Eigen/Sparse>
//#include<Eigen/SparseLU>
#include <Eigen/SuperLUSupport>
//#include<Eigen/IterativeLinearSolvers>
using namespace std;

void CStripModel::mesh()
{
	int i, j;
	double tmp;	//临时变量

	//--------------计算压扁半径、接触弧长、变形抗力、中性角--------------//
	rollRadiusDF = wrRadius*(1+2.2e-11*rollingForce/stripWidth/(thickInMid-thickOutMid));//Hitchcock公式计算压扁半径
	lc = sqrt(rollRadiusDF*(thickInMid-thickOutMid));	

	if (nIterT==0)	strength=estimateStress();		//之后采用迭代修正，以保证总轧制力等于设定值

	angleN = estimateNeutralAngle();
	//cout<<"lc="<<lc*1e3<<"   stressK="<<strength*1e-6<<"   estimateXn="<<wrRadius*sin(angleN)*1e3<<endl;

	//--------------设定横向位移--------------//
	//定义各流线x坐标（纵划分）	！！！暂时等差划分
	vector<double> cXset(NoPointsX,0);
	linspace(cXset,-lc,0.0,NoPointsX);	
	//定义入口各流线y坐标（横向划分）
	double cYset[2*NoPointsY-1];
		////分区域等距划分
	//int iRefine=(NoPointsY-1)/4;		//边部网格细化单元数
	//int iElse=(NoPointsY-1)-iRefine;		//中部单元数，其间距是边部的两倍	；轧辊对应单元总数为4*iElse+2*iRefine+1
	//double dxRefine=stripWidth/2/(4*iElse+2*iRefine+1);		//边部单元中心距边部的距离
	//for (j=0;j<NoPointsY;j++)
	//{
	//	if (j==0)
	//		cYset[j]=0;
	//	else if (j<=iElse)
	//		cYset[j]=cYset[j-1]+4*dxRefine;
	//	else
	//		cYset[j]=cYset[j-1]+2*dxRefine;
	//	//cout<<1e3*cYset[j]<<endl;
	//}
		////变距离划分：等比例数列
	double kMax2Min=2;		//中部最大间距与边部最小间距比例
	double kCyMesh=pow(kMax2Min, 1.0/(NoPointsY-2));
	double dyBase;
	if (kCyMesh>1)
		dyBase=(kMax2Min*kCyMesh-1)/(kCyMesh-1)+0.5;
	else
		dyBase=NoPointsY-1+0.5;
	dyBase=stripWidth/2/dyBase;
	cYset[2*NoPointsY-2]=stripWidth/2-dyBase/2; //距边部半个单位距离
	cYset[0] = dyBase / 2 - stripWidth / 2;
	for (j=2*NoPointsY-3; j>NoPointsY-1; j--)
	{
		cYset[j]=cYset[j+1]-dyBase;
		cYset[2 * NoPointsY - 2 - j] = -cYset[j];
		dyBase*=kCyMesh;
		//cout<<1e3*cYset[j]<<endl;
	}
	cYset[NoPointsY - 1]=0;

	//变形抗力的横向分布
	a_Ks[0]=1;
	if (iFlagKs==1)	{a_Ks[1]=-0.0468; a_Ks[2]=0.6333;a_Ks[3]=-3.0821;a_Ks[4]=6.7306;a_Ks[5]=-6.7729;a_Ks[6]=2.6417;a_Ks[7]=0;a_Ks[8]=0;}	//50度温差
	else	if (iFlagKs==0)	{a_Ks[1]=0; a_Ks[2]=0; a_Ks[3]=0; a_Ks[4]=0; a_Ks[5]=0; a_Ks[6]=0;a_Ks[7]=0;a_Ks[8]=0;}//无
	else	if (iFlagKs==2)	{a_Ks[1]=-0.0763; a_Ks[2]=1.0340; a_Ks[3]=-5.0406; a_Ks[4]=11.0319; a_Ks[5]=-11.1274; a_Ks[6]=4.3392;a_Ks[7]=0;a_Ks[8]=0;}//75度温差
	else	if (iFlagKs==3)	{a_Ks[1]=-0.1104; a_Ks[2]=1.4977; a_Ks[3]=-7.3120; a_Ks[4]=16.0338; a_Ks[5]=-16.2054; a_Ks[6]=6.3177;a_Ks[7]=0;a_Ks[8]=0;}//100度温差
	else	if (iFlagKs==4)	{a_Ks[1]=0; a_Ks[2]=0; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0;a_Ks[7]=0;a_Ks[8]=0.09;}//50度温差  只有六次项
	else	if (iFlagKs==11)	{a_Ks[1]=0; a_Ks[2]=0; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0;a_Ks[7]=0;a_Ks[8]=0.09;}//各个机架不同分布	F1
	else	if (iFlagKs==12)	{a_Ks[1]=0; a_Ks[2]=0.01; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0;a_Ks[7]=0;a_Ks[8]=0.08;}//各个机架不同分布	F2
	else	if (iFlagKs==13)	{a_Ks[1]=0; a_Ks[2]=0.02; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0;a_Ks[7]=0;a_Ks[8]=0.07;}//各个机架不同分布	F3
	else	if (iFlagKs==14)	{a_Ks[1]=0; a_Ks[2]=0.03; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0;a_Ks[7]=0;a_Ks[8]=0.06;}//各个机架不同分布	F4
	else	if (iFlagKs==15)	{a_Ks[1]=0; a_Ks[2]=0.03; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0.01;a_Ks[7]=0;a_Ks[8]=0.05;}//各个机架不同分布	F5
	else	if (iFlagKs==16)	{a_Ks[1]=0; a_Ks[2]=0.03; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0.02;a_Ks[7]=0;a_Ks[8]=0.04;}//各个机架不同分布	F6
	else	if (iFlagKs==17)	{a_Ks[1]=0; a_Ks[2]=0.03; a_Ks[3]=0; a_Ks[4]=0.01; a_Ks[5]=0; a_Ks[6]=0.03;a_Ks[7]=0;a_Ks[8]=0.03;}//各个机架不同分布	F7

	double a_Ks_avg=a_Ks[0]+a_Ks[1]+a_Ks[2]/2+a_Ks[3]/3+a_Ks[4]/4+a_Ks[5]/5+a_Ks[6]/6+a_Ks[7]/7+a_Ks[8]/8;
	double a_Ks_max=a_Ks[0]+a_Ks[1]+a_Ks[2]+a_Ks[3]+a_Ks[4]+a_Ks[5]+a_Ks[6]+a_Ks[7]+a_Ks[8];
	double a_E_max=1+dTemp/1000*(2.1*1e11/youngsModulus-1);		//弹性模量的边中比列，考虑温差
	for (j=0;j<2*NoPointsY-1;j++)
	{
		double yN=cYset[j]/stripWidth*2;	//归一化坐标
		if (yN < 0)
			yN = -yN;
		double k=(a_Ks[0]+a_Ks[1]*yN+a_Ks[2]*pow(yN, 2)+a_Ks[3]*pow(yN, 3)+a_Ks[4]*pow(yN, 4)+a_Ks[5]*pow(yN, 5)+a_Ks[6]*pow(yN, 6)+a_Ks[7]*pow(yN, 7)+a_Ks[8]*pow(yN, 8))/a_Ks_avg;
		k=(k-1)*dTemp/50+1;

		for (i=0;i<NoPointsX;i++)
			Ks0[i][j] = k*strength/sqrt(3.0);
		if (nIterT==0)
		{
			for (i=0;i<NoPointsX;i++)
				Ks[i][j] = k*strength/sqrt(3.0);
		}
		else
		{
			//补偿Sxz与Syz的影响
			double sXZ, sYZ;
			for (i=0;i<NoPointsX;i++)
			{
				sXZ=fricX[i][j]-dthkDx[i][j]/2*alph[i][j];
				sYZ=fricY[i][j]+dthkDx[i][j]/2*sXY[i][j];
				Ks[i][j] = sqrt(T2(k*strength/sqrt(3.0))-T2(sXZ)/4-T2(sYZ)/4);	
			}
		}
		//cout<<k<<"  "<<1e-6*Ks[NoPointsX-1][j]<<endl;

		if (iFlagKs==0)
			A_E[j]=youngsModulus;
		else
		{
			//A_E[j]=youngsModulus*(1+(k*a_Ks_avg-1)/(a_Ks_max-1)*(a_E_max-1));
			if (j< 1.4*NoPointsY - 1 && j > 0.6*NoPointsY - 1)
				A_E[j]=youngsModulus;
			else
				A_E[j]=youngsModulus*(1+(k*a_Ks_avg-1)/(a_Ks_max-1)*(a_E_max-1));
		}
		//cout<<1e-11*A_E[j]<<endl;
	}

	//出口横向流动设定 ！！！暂时预设1mm宽展，三次分布
	for (i=0;i<2*NoPointsY-1;i++)
	{
		if (nIterT==0)
		{
			tmp=cYset[i]/stripWidth*2;
			rYset[i]=pow(tmp,3)*dW;
		}
	}
	//各点坐标、横向位移
	for (j=0;j<2*NoPointsY-1;j++)
	{
		if (nIterT==0)
		{
			a5_s[j]=-8.5928;					//计算结果拟合数据
			a4_s[j]=-18.652;
			a3_s[j]=-13.551;
			a2_s[j]=-4.9469;
			a1_s[j]=-a5_s[j]+a4_s[j]-a3_s[j]+a2_s[j]+1;
			//a1_s[j]=0;
			//a2_s[j]=0;
			//a3_s[j]=4;
			//a4_s[j]=-3*a2_s[j]+2*a3_s[j]-5;
			//a5_s[j]=-2*a2_s[j]+a3_s[j]-4;
		}

		for (i=0;i<NoPointsX;i++)
		{
			cX[i][j]=cXset[i];
			if (nIterT==0)
			{
				double x=cX[i][j]/lc;
				//tmp=1+4*pow(x,3)+3*pow(x,4);	
				tmp=1+a1_s[j]*x+a2_s[j]*pow(x,2)+a3_s[j]*pow(x,3)+a4_s[j]*pow(x,4)+a5_s[j]*pow(x,5);		//横向位移的纵向分布函数，用于初始化
				rY[i][j]=rYset[j]*tmp;
				if(i==NoPointsX-1)
					rY[i][j]=rY[i-1][j];
				rYUpdate[i][j]=rY[i][j];
			}
			cY[i][j]=cYset[j]+rY[i][j];
			//cout<<cY[i][j]*1e3<<" ";
		}
		//cout<<endl;
	}

	//--------------设定厚度分布--------------//
	double C6in=0;//1e-6;
	double a6in=-12*sqrt(3.0)*C6in;
	double a4in=-4*C4in-1.5*a6in;
	double a2in=-C2in-a4in-a6in;
	double a8in=0;
	//a8in = -475*1e-6; a6in = 500*1e-6; a4in = -150*1e-6; a2in = -50*1e-6;
	thickInAvg=thickInMid+a2in/3+a4in/5+a6in/7+a8in/9;
	//double a4in=-4*C4in;
	//double a2in=-C2in-a4in;
	//thickInAvg=thickInMid+a2in/3+a4in/5;
	double a4out=-4*C4out;
	double a2out=-C2out-a4out;
	thickOutAvg=thickOutMid+a2out/3+a4out/5;
	double widthInEdge=stripWidth/2-egdeLen;
	double yEdge = stripWidth/2/widthInEdge;
	double dProfEdge=-(C2in+EDin)-(a2in*T2(yEdge)+a4in*T4(yEdge)+a6in*T6(yEdge)+a8in*T8(yEdge));
	//double dProfEdge=-(C2in+EDin)-(a2in*T2(yEdge)+a4in*T4(yEdge));

	if (nIterT==0)
	{
		if (standNo== NoStand_Start-1)
		{
			for (j=0;j<2*NoPointsY-1;j++)
			{
				//入口厚度
				//double yN=cY[0][j]/cY[0][NoPointsY-1];
				double yN = cY[0][j]/widthInEdge;	//归一化坐标
				thickIn[j] = thickInMid + a2in*pow(yN,2) + a4in*pow(yN,4) + a6in*pow(yN,6) + a8in*pow(yN,8);
				if (yN>1)		thickIn[j] += dProfEdge*(0*pow((yN-1)/(yEdge-1), 2)+1*pow((yN-1)/(yEdge-1), 4));
				//cout<<yN<<"  "<<1e6*thickIn[j]<<endl;

				//中间坯凸度为0
				//thickIn[j] = thickInMid;

				//入口平坦度
				yN=cY[0][j]/stripWidth*2;
				flatIn[j]=f2In/3-f2In*pow(yN,2);

				//出口厚度
				//yN=cY[NoPointsX-1][j]/cY[NoPointsX-1][NoPointsY-1];//归一化坐标
				//thickOut[j] = thickOutMid + a2out*pow(yN,2) + a4out*pow(yN,4);
				thickOut[j] = thickIn[j]*thickOutMid/thickInMid;

				dh[j] = (thickOut[j] - thickOutMid)*1e3;
			}
		}
		else
		{
			for (j=0;j<2*NoPointsY-1;j++)
			{
				thickIn[j] =  t_profileIn[j];
				flatIn[j]= t_flatnessIn[j];

				//double yN=cY[NoPointsX-1][j]/cY[NoPointsX-1][NoPointsY-1];//归一化坐标
				//thickOut[j] = thickOutMid + a2out*pow(yN,2) + a4out*pow(yN,4);
				thickOut[j] = thickIn[j]*thickOutMid/thickInMid;

				dh[j] = (thickOut[j] - thickOutMid)*1e3;
			}
		}
	}
	else 
	{
		//double kUp=0.2;
		for (j=0;j<2*NoPointsY-1;j++)
		{
			thickOut_Old[j]=thickOut[j];		//轧件模型中的厚度分布
			thickOut[j]=thickOutMid + dh[j]*1e-3;		
		}
	}

	for (i=0;i<NoPointsX;i++)
	{
		for (j=0;j<2*NoPointsY-1;j++)
		{
			//初始化厚度分布时，辊径不考虑辊形
			if (nIterT == 0)
			{
				//thick[i][j] = thickOut[j] + 2*(rollRadiusDF - sqrt(pow(rollRadiusDF, 2) - pow(cX[i][j], 2)));//全厚
				thick[i][j] = thickOut[j] + (thickIn[j] - thickOut[j])*pow(cX[i][j] / lc, 2);//抛物线近似
			}
			else
			{
				//double rollRadiusDF_y = R_wr[j] * (1 + 2.2e-11*rollingForce / stripWidth / (thickInMid - thickOutMid));//Hitchcock公式计算压扁半径
				//thick[i][j] = thickOut[j] + 2*(rollRadiusDF_y - sqrt(pow(rollRadiusDF_y, 2) - pow(cX[i][j], 2)));
				thick[i][j] = thickOut[j] + (thickIn[j] - thickOut[j])*pow(cX[i][j] / lc, 2);//抛物线近似
			}
			//cout<<thick[i][j]*1e3<<" ";
		}
		//cout<<endl;
	}

	//--------------导数--------------//
	//中部流线
	for (j=1;j<2*NoPointsY-2;j++)
	{
		dY0[j]=(cYset[j+1]-cYset[j-1])/2;
		dY1[j]=(cY[NoPointsX-1][j+1]-cY[NoPointsX-1][j-1])/2;
		for (i=0;i<NoPointsX;i++)
		{
			if(j== NoPointsY - 1)
				drYDy0[i][j]=	(rY[i][j+1]-rY[i][j-1])/(cYset[j+1]-cYset[j-1]);	//向后差分，保证与前张力相关 	//(rY[i][j+1]-rY[i][j-1])/(cYset[j+1]-cYset[j-1]);
			else if (j< NoPointsY - 1)
				drYDy0[i][j] = (rY[i][j + 1] - rY[i][j]) / (cYset[j+1] - cYset[j]);	//向后差分，保证与前张力相关 	//(rY[i][j+1]-rY[i][j-1])/(cYset[j+1]-cYset[j-1]);
			else
				drYDy0[i][j] = (rY[i][j] - rY[i][j - 1]) / (cYset[j] - cYset[j - 1]);	//向后差分，保证与前张力相关 	//(rY[i][j+1]-rY[i][j-1])/(cYset[j+1]-cYset[j-1]);

			//drYDy0[i][j] = (rY[i][j + 1] - rY[i][j - 1]) / (cYset[j + 1] - cYset[j - 1]);	//向后差分，保证与前张力相关 	//(rY[i][j+1]-rY[i][j-1])/(cYset[j+1]-cYset[j-1]);
			dthkDy[i][j]=(thick[i][j+1]-thick[i][j-1])/(cY[i][j+1]-cY[i][j-1]);
		}
	}
	//边部流线
	dY0[0] = (cYset[1] - cYset[0]) / 2 + stripWidth / 2 + cYset[0];
	dY1[0] = (cY[NoPointsX - 1][1] - cY[NoPointsX - 1][0]) / 2 + stripWidth / 2 + cY[NoPointsX - 1][0];
	dY0[2 * NoPointsY - 2]=(cYset[2 * NoPointsY - 2]-cYset[2 * NoPointsY - 3])/2+stripWidth/2-cYset[2 * NoPointsY - 2];
	dY1[2 * NoPointsY - 2]=(cY[NoPointsX-1][2 * NoPointsY - 2]-cY[NoPointsX-1][2 * NoPointsY - 3])/2+stripWidth/2-cY[NoPointsX-1][2 * NoPointsY - 2];
	for (i=0;i<NoPointsX;i++)
	{
		drYDy0[i][0] = (rY[i][1] - rY[i][0]) / (cYset[1] - cYset[0]);
		dthkDy[i][0] = (thick[i][1] - thick[i][0]) / (cY[i][1] - cY[i][0]);
		drYDy0[i][2 * NoPointsY - 2]=(rY[i][2 * NoPointsY - 2]-rY[i][2 * NoPointsY - 3])/(cYset[2 * NoPointsY - 2]-cYset[2 * NoPointsY - 3]);
		dthkDy[i][2 * NoPointsY - 2]=(thick[i][2 * NoPointsY - 2]-thick[i][2 * NoPointsY - 3])/(cY[i][2 * NoPointsY - 2]-cY[i][2 * NoPointsY - 3]);
	}
	//入口
	for (j=0;j<2*NoPointsY-1;j++)
	{
		drYDx[0][j]=(rY[0][j]-0)/(cX[1][j]-cX[0][j]);//测试入口延伸点			//(rY[1][j]-rY[0][j])/(cX[1][j]-cX[0][j]); 
		dthkDx[0][j]=(thick[1][j]-thick[0][j])/(cX[1][j]-cX[0][j]);
	}
	//中部
	for (i=1;i<NoPointsX;i++)
	{
		for (j=0;j<2*NoPointsY-1;j++)
		{
			drYDx[i][j]=(rY[i][j]-rY[i-1][j])/(cX[i][j]-cX[i-1][j]);	//向后差分			//(rY[i+1][j]-rY[i][j])/(cX[i+1][j]-cX[i][j]);	//向前差分
			dthkDx[i][j]=(thick[i][j]-thick[i-1][j])/(cX[i][j]-cX[i-1][j]);
		}
	}

	//节点长度宽度
	for (i = 0; i < NoPointsX; i++)
	{
		for (j = 0; j < 2*NoPointsY-1; j++)
		{
			if (i == 0)
			{
				dX[i][j] = (cX[i + 1][j] - cX[i][j]) / 2;
			}
			else if (i == NoPointsX - 1)
			{
				dX[i][j] = (cX[i][j] - cX[i - 1][j]) / 2;
			}
			else
			{
				dX[i][j] = (cX[i + 1][j] - cX[i - 1][j]) / 2;
			}
		}
	}
	for (i = 0; i < NoPointsX; i++)
	{
		for (j = 0; j < 2*NoPointsY-1; j++)
		{
			if (j == 0)
			{
				dY[i][j] = (cY[i][j + 1] - cY[i][j]) / 2 + stripWidth / 2 + cY[i][j];
			}
			else if (j == 2 * NoPointsY - 2)
			{
				dY[i][j] = (cY[i][j] - cY[i][j - 1]) / 2 + stripWidth / 2 - cY[i][j];
			}
			else
			{
				dY[i][j] = (cY[i][j + 1] - cY[i][j - 1]) / 2;
			}
		}
	}
	//出口
	//for (j=0;j<NoPointsY;j++)
	//{
	//	drYDx[NoPointsX-1][j]=0; 
	//	dthkDx[NoPointsX-1][j]=0; 
	//}
}

double CStripModel::estimateStress()
{
	const int N = 50;
	const double mu = fricCoef;
	int i;

	double h0 = thickInMid/2;
	double h1 = thickOutMid/2;
	double averagePressure = rollingForce/stripWidth/lc;

	double leftPressure[N]={0};
	double rightPressure[N]={0};
	vector<double> x(N,0);
	linspace(x,-lc,0.0,N);

	double h[N];
	for(i=0; i<N; i++)
		h[i] = h1 + x[i] * x[i] * (h0 - h1) / lc / lc;

	double dx = lc / (N-1);

	leftPressure[0] = 1.0;
	rightPressure[N-1] = 1.0;

	for(i=0; i<N-1; i++)
	{
		leftPressure[i+1] = leftPressure[i] + 4.0 / std::sqrt(3.0) * (h[i+1]-h[i]) / (h[i+1]+h[i])
			+ 2.0 * mu * leftPressure[i] * dx / (h[i+1]+h[i]);
		rightPressure[N-i-2] = rightPressure[N-i-1] - 4.0 /sqrt(3.0) * (h[N-i-1]-h[N-i-2]) / (h[N-i-1]+h[N-i-2])
			+ 2.0 * mu * rightPressure[N-i-1] * dx / (h[N-i-1]+h[N-i-2]);
	}

	for(i=0; i<N; i++)
		leftPressure[i] = min(leftPressure[i],rightPressure[i]);

	double sum = 0.5 * (leftPressure[0] + leftPressure[N-1]);
	for(i=1; i<N-1; i++)
		sum += leftPressure[i];
	sum *= dx/lc;
	sum = averagePressure / sum;

	return sum;
}

double CStripModel::estimateNeutralAngle()
{
	double e=(thickInMid-thickOutMid)/thickInMid;
	double k=sqrt(thickOutMid/rollRadiusDF);
	double angle = 0.5*atan(sqrt(e/(1-e))) + PI/8*log(1-e)*k + 0.5*k*(tensionOutAvg-tensionInAvg)/strength;
	angle =k*tan(angle);
	return angle;
}

void CStripModel::tensionOutDistri()
{
	double sumT=0;
	double sumW=0;
	double avg=0;

	//算法1
	speedOutAvg=0;
	for (int j=0;j<2*NoPointsY-1;j++)
	{
		speedOutAvg+=speedInAvg*(1+flatIn[j]*1e-5)*thickIn[j]/thickOut[j]/(1+drYDy0[NoPointsX-1][j])*dY1[j]*thickOut[j];
		sumW+=dY1[j]*thickOut[j];
	}
	speedOutAvg /= sumW;

	for (int j=0;j<2*NoPointsY-1;j++)
	{
		double eT=A_E[j]/(1-poissonNumber*poissonNumber);
		//tensionOut[j]=-eT*(speedInAvg*(1+flatIn[j]*1e-5)/speedOutAvg*thickIn[j]/thickOut[j]*(1-drYDy0[NoPointsX-1][j])-1);
		tensionOut[j]=-eT*(speedInAvg*(1+flatIn[j]*1e-5)/speedOutAvg*thickIn[j]/thickOut[j]/(1+drYDy0[NoPointsX-1][j])-1);
		//tensionOut[j] = -eT * (speedInAvg*(1 + flatIn[j] * 1e-5) / speedOutAvg * thickIn[j] / thickOutMid * (1 - drYDy0[NoPointsX - 1][j] - dh[j]*1e-3 / thickOutMid) - 1);
		sumT+=tensionOut[j]*dY1[j]*thickOut[j];
	}
	avg=sumT/sumW;
	for (int j=0;j<2*NoPointsY-1;j++)
	{
		double eT=A_E[j]/(1-poissonNumber*poissonNumber);
		flatOut[j] = -(tensionOut[j]-avg)/eT*1e5;
		tensionOut[j] -=avg-tensionOutAvg;
		//cout<<1e-6*tensionOut[j]<<endl;
	}
}

double CStripModel::estimateSpeedIn()
{
	double xN = -rollRadiusDF*sin(angleN);
	double vxN = rollSpeed*cos(angleN);
	double hN= thickOutMid + (thickInMid-thickOutMid)*pow(xN/lc,2);
	return vxN*hN/thickInMid;
}

void CStripModel::speed()
{
	int i, j;
	for (i=0;i<2*NoPointsY-1;i++)
		speedIn[i]= speedInAvg*(1+flatIn[i]*1e-5);

	for (i=0;i<NoPointsX;i++)
	{
		for (j=0;j< 2 * NoPointsY - 1;j++)
		{
			vX[i][j]=speedIn[j]*thickIn[j]/thick[i][j]/(1+drYDy0[i][j]);
			vY[i][j]=drYDx[i][j]*vX[i][j];
			vsX[i][j]=vX[i][j]*sqrt(1+pow(dthkDx[i][j],2)/4)-rollSpeed;
			vsY[i][j]=vY[i][j]*sqrt(1+pow(dthkDy[i][j],2)/4);
			vs[i][j] = sqrt(pow(vsX[i][j],2)+pow(vsY[i][j],2));
		}
	}

	////计算各流线的中性点坐标
	//for (j=0;j<NoPointsY;j++)
	//{
	//	for (i=0;i<NoPointsX-1;i++)
	//	{
	//		xNP[j]=0;
	//		iXn[j]=NoPointsX-1;
	//		if(vsX[i][j]<0 && vsX[i+1][j]>=0)
	//		{
	//			xNP[j]=(vsX[i+1][j]*cX[i][j]-vsX[i][j]*cX[i+1][j])/(vsX[i+1][j]-vsX[i][j]);	//！！线性差值
	//			iXn[j]=i;
	//			break;
	//		}
	//	}
	//}

	////极限预位移
	//double dn;	//接触斑点直径
	//double tmp;
	//double pAvg=rollingForce/stripWidth/lc;
	//tmp=pow(pAvg/3/0.9/strength, 0.5/1.95);
	//dn=2*sqrt(2*0.012*0.003/1.95)*tmp;
	//rsMax=1.45*dn*1e-3;

	////滑动预位移
	//double sum;
	//double xSlide0[NoPointsY];	//前滑区的滑动-粘着交接线坐标
	//int ixSlide0[NoPointsY];	//前滑区的滑动-粘着交接线坐标对应序号
	//for (j=0;j<NoPointsY;j++)
	//{
	//	//纵向
	//	int ix=iXn[j];
	//	//前滑区
	//	rsX[ix][j]=vsX[ix][j]/vX[ix][j]/2*(xNP[j]-cX[ix][j]);
	//	sum=rsX[ix][j];
	//	for (i=ix-1;i>=0;i--)
	//	{
	//		sum+=(vsX[i][j]/vX[i][j]+vsX[i+1][j]/vX[i+1][j])/2*(cX[i+1][j]-cX[i][j]);
	//		rsX[i][j]=sum;
	//	}
	//	for (i=ix-1;i>=0;i--)
	//	{
	//		if(rsX[i][j]<-rsMax)
	//		{
	//			xSlide0[j]=linearInterp(-rsMax, rsX[i][j], rsX[i+1][j], cX[i][j], cX[i+1][j]);
	//			ixSlide0[j]=i;
	//			break;
	//		}
	//	}
	//	//后滑区
	//	if (ix<NoPointsX-1)
	//	{
	//		rsX[ix+1][j]=vsX[ix+1][j]/vX[ix][j]/2*(cX[ix+1][j]-xNP[j]);
	//		sum=rsX[ix+1][j];
	//		for (i=ix+1;i<NoPointsX;i++)
	//		{
	//			sum+=(vsX[i][j]/vX[i][j]+vsX[i-1][j]/vX[i-1][j])/2*(cX[i][j]-cX[i-1][j]);
	//			rsX[i][j]=sum;
	//		}
	//	}

	//	//横向、综合
	//	double rYslide0;	//前滑区的滑动-粘着交接线处的横向位移
	//	for (i=0;i<NoPointsX;i++)
	//	{
	//		if (i<=ixSlide0[j])
	//		{
	//			rsY[i][j]=rY[i][j];
	//			if (i==ixSlide0[j])
	//				rYslide0=linearInterp(xSlide0[j], cX[i][j], cX[i+1][j], rY[i][j], rY[i+1][j]);
	//		}
	//		else
	//			rsY[i][j]=rY[i][j]-rYslide0;		//进入粘着区，横向位移重新算起

	//		//综合
	//		rs[i][j]=sqrt(pow(rsX[i][j],2)+pow(rsY[i][j],2));
	//	}
	//}

	//摩擦力大小与流速相关的测试，针对摩擦系数不连续的问题
	//摩擦系数：后滑区为正；向中部横向流动为正
	//vsMax=sqrt(2*(vsX[NoPointsX-1][0]-vsX[0][0])/lc*rollSpeed*rsMax);		//估计最大预位移处对应的滑动速度
	vsMax = 5e-3*rollSpeed;		//直接通过比例系数确定阈值		分段函数时 0.03*rollSpeed

	for (i=0;i<NoPointsX;i++)
	{
		for (j=0;j<2*NoPointsY-1;j++)
		{
			//if(fabs(vs[i][j])>vsMax)		//rs[i][j]>rsMax
			//{
			//	cFricX[i][j] = -vsX[i][j]/vs[i][j];		//这里只计算比例，在得到轧制力后再乘以摩擦系数
			//	cFricY[i][j] = -vsY[i][j]/vs[i][j];
			//}
			//else
			//{
			//	cFricX[i][j] = -vsX[i][j]/vsMax;		
			//	cFricY[i][j] = -vsY[i][j]/vsMax;
			//	//预位移算法存在不连续问题
			//	//cFricX[i][j] = -rsX[i][j]/rsMax;
			//	//cFricY[i][j] = -rsY[i][j]/rsMax;
			//}

			//连续函数，一种用于FEM中处理方法
			cFricX[i][j] = -vsX[i][j]/vs[i][j]*2*atan(vs[i][j]/vsMax)/PI;		//这里只计算比例，在得到轧制力后再乘以摩擦系数
			cFricY[i][j] = -vsY[i][j]/vs[i][j]*2*atan(vs[i][j]/vsMax)/PI;
		}
	}

	//单纯库伦摩擦
	//for (i=0;i<NoPointsX;i++)
	//{
	//	for (j=0;j<NoPointsY;j++)
	//	{
	//		cFricX[i][j] = -vsX[i][j]/vs[i][j];		//这里只计算比例，在得到轧制力后再乘以摩擦系数
	//		cFricY[i][j] = -vsY[i][j]/vs[i][j];
	//	}
	//}
}

void CStripModel::strainRate()
{
	int i, j;

	//--------------计算速度偏导数-------------//
	//中部流线
	for (j = 1; j < 2 * NoPointsY - 2; j++)
	{
		for (i = 0; i < NoPointsX; i++)
		{
			if (j == NoPointsY - 1)
			{
				dvXDy[i][j] = 0;
				dvYDy[i][j] = (vY[i][j] - vY[i][j - 1]) / (cY[i][j] - cY[i][j - 1]);	//	(vY[i][j+1]-vY[i][j-1])/(cY[i][j+1]-cY[i][j-1]);
			}
			else if (j < NoPointsY - 1)
			{
				dvXDy[i][j] = (vX[i][j + 1] - vX[i][j]) / (cY[i][j + 1] - cY[i][j]);	//	(vX[i][j+1]-vX[i][j-1])/(cY[i][j+1]-cY[i][j-1]);	
				dvYDy[i][j] = (vY[i][j + 1] - vY[i][j]) / (cY[i][j + 1] - cY[i][j]);	//	(vY[i][j+1]-vY[i][j-1])/(cY[i][j+1]-cY[i][j-1]);
			}
			else
			{
				dvXDy[i][j] = (vX[i][j] - vX[i][j - 1]) / (cY[i][j] - cY[i][j - 1]);	//	(vX[i][j+1]-vX[i][j-1])/(cY[i][j+1]-cY[i][j-1]);	
				dvYDy[i][j] = (vY[i][j] - vY[i][j - 1]) / (cY[i][j] - cY[i][j - 1]);	//	(vY[i][j+1]-vY[i][j-1])/(cY[i][j+1]-cY[i][j-1]);
			}
		}
	}
	//边部流线
	for (i=0;i<NoPointsX;i++)
	{
		dvXDy[i][2 * NoPointsY - 2] = (vX[i][2 * NoPointsY - 2] - vX[i][2 * NoPointsY - 3]) / (cY[i][2 * NoPointsY - 2] - cY[i][2 * NoPointsY - 3]);
		dvYDy[i][2 * NoPointsY - 2] = (vY[i][2 * NoPointsY - 2] - vY[i][2 * NoPointsY - 3]) / (cY[i][2 * NoPointsY - 2] - cY[i][2 * NoPointsY - 3]);
		dvXDy[i][0] = (vX[i][1] - vX[i][0]) / (cY[i][1] - cY[i][0]);
		dvYDy[i][0] = (vY[i][1] - vY[i][0]) / (cY[i][1] - cY[i][0]);
	}
	//入口
	for (j=0;j<2*NoPointsY-1;j++)
	{
		dvXDx[0][j]=(vX[1][j]-vX[0][j])/(cX[1][j]-cX[0][j]);		//(vX[0][j]-speedIn[j])/(cX[1][j]-cX[0][j]);//测试入口外插
		dvYDx[0][j]=(vY[1][j]-vY[0][j])/(cX[1][j]-cX[0][j]);		//(vY[0][j]-0)/(cX[1][j]-cX[0][j]);			
	}
	//中部
	for (i=1;i<NoPointsX;i++)
	{
		for (j=0;j< 2 * NoPointsY - 1;j++)
		{
			dvXDx[i][j]=(vX[i][j]-vX[i-1][j])/(cX[i][j]-cX[i-1][j]);	//后插 //dvXDx[i][j]=(vX[i+1][j]-vX[i-1][j])/(cX[i+1][j]-cX[i-1][j]);
			dvYDx[i][j]=(vY[i][j]-vY[i-1][j])/(cX[i][j]-cX[i-1][j]);
		}
	}
	//出口
	//for (j=0;j<NoPointsY;j++)
	//{
	//	dvXDx[NoPointsX-1][j]=0; 
	//	dvYDx[NoPointsX-1][j]=0; 
	//}

	//应变速度
	for (i=0;i<NoPointsX;i++)
	{
		for (j=0;j< 2 * NoPointsY - 1;j++)
		{
			erX[i][j]=dvXDx[i][j];
			erY[i][j]=dvYDy[i][j];
			erZ[i][j]=-erX[i][j]-erY[i][j];
			/////////////////////////////////调试
			//测试不考虑切应力
			//cerXY[i][j]=0;
			cerXY[i][j]=dvXDy[i][j]+dvYDx[i][j];
			///////////////////////////////
			eH[i][j]=2*sqrt(pow(erX[i][j],2)-erY[i][j]*erZ[i][j]+pow(cerXY[i][j],2)/4);

			//剪应力
			if (i<NoPointsX-1)
			{
				sXY[i][j]=Ks[i][j]*cerXY[i][j]/eH[i][j];
			}
			else	
			{
				if (eH[i][j])
					sXY[i][j]=Ks[i][j]*cerXY[i][j]/eH[i][j];
				else
					sXY[i][j]=sXY[i-1][j];	//！！！可用出口平面应变
			}
		}
	}
}

void CStripModel::pressureXB()
{
	int i, j;

	for (i=NoPointsX-1;i>=0;i--)
	{
		for (j=0;j< 2 * NoPointsY - 1;j++)
		{
			//alph, beta
			alph[i][j]=-2*Ks[i][j]*(2*erX[i][j]+erY[i][j])/eH[i][j];
			beta[i][j]=-2*Ks[i][j]*(erX[i][j]+2*erY[i][j])/eH[i][j];

			//dcerXYhDy
			if (j==0)	//边部流线	边界条件sXY=0
				dcerXYhDy[i][0]=2*(sXY[i][0]*thick[i][0]-0*thick[i][0])/(cY[i][1]-cY[i][0]);
			else if (j==2 * NoPointsY - 2)	//边部流线	边界条件sXY=0
				dcerXYhDy[i][2 * NoPointsY - 2]=2*(0*thick[i][2 * NoPointsY - 2]-sXY[i][2 * NoPointsY - 2]*thick[i][2 * NoPointsY - 2])/(cY[i][2 * NoPointsY - 2]-cY[i][2 * NoPointsY - 3]);
			else if(j < NoPointsY - 1)
				dcerXYhDy[i][j] = (sXY[i][j] * thick[i][j] - sXY[i][j-1] * thick[i][j-1]) / (cY[i][j] - cY[i][j-1]);
			else//中部流线
				dcerXYhDy[i][j]=(sXY[i][j+1]*thick[i][j+1]-sXY[i][j]*thick[i][j])/(cY[i][j+1]-cY[i][j]);


			//sX
			if (i == NoPointsX - 1)
			{
				sX[i][j] = tensionOut[j];		//tensionOut_Set[j];	
			}
			else
			{
				//纵向平衡方程
				sX[i][j] = (sX[i + 1][j] * thick[i + 1][j] + (cX[i + 1][j] - cX[i][j])*(dcerXYhDy[i + 1][j] + 2 * fricX[i + 1][j] + pressure[i + 1][j] * dthkDx[i + 1][j])) / thick[i][j];
			}
			//注：除第一次迭代使用计算的
			if (nIterT == 0)
			{
				//轧制力、摩擦系数和摩擦力
				pressure[i][j] = -sX[i][j] - alph[i][j];	//轧制力估计
			}
			////轧制力、摩擦系数和摩擦力
			//pressure[i][j] = -sX[i][j] - alph[i][j];	//轧制力估计

			if (pressure[i][j]<0)
			{
				cFricX[i][j]=0;
				cFricY[i][j]=0;
			}
			else
			{
				cFricX[i][j]*=min(fricCoef, fabs(Ks0[i][j]/pressure[i][j]));		
				cFricY[i][j]*=min(fricCoef, fabs(Ks0[i][j]/pressure[i][j]));
			}

			kPres2sZ[i][j]=1-dthkDx[i][j]*cFricX[i][j];

			if (nIterT == 0)
			{
				pressure[i][j] = (-sX[i][j] - alph[i][j]) / kPres2sZ[i][j];	//轧制力精确
			}
			
			//pressure[i][j] = (-sX[i][j] - alph[i][j]) / kPres2sZ[i][j];	//轧制力精确

			fricX[i][j]=cFricX[i][j]*pressure[i][j];
			fricY[i][j]=cFricY[i][j]*pressure[i][j];

			//sY
			if (j < NoPointsY - 1)
			{
				sY[i][j] = kPres2sZ[i][j] * pressure[i][j] + beta[i][j];
			}
			else
			{
				sY[i][j] = -kPres2sZ[i][j] * pressure[i][j] - beta[i][j];
			}
		}
	}

	//初始化线轧制力
	if (nIterT == 0)
	{
		for (j = 0; j < 2 * NoPointsY - 1; j++)
		{
			pressureLine[j] = 0;
			for (i = 0; i < NoPointsX; i++)
			{
				pressureLine[j] += pressure[i][j] * dX[i][j];
			}
		}
	}
	

	//入口张力，不算厚度吗
	tensionInAvgCal=0;
	for (j=0;j<2*NoPointsY-1;j++)
	{
		tensionIn[j]=sX[0][j];
		tensionInAvgCal+=tensionIn[j]*dY0[j];
	}
	tensionInAvgCal /=stripWidth;

	//横向平衡方程
	FLmax=0;
	for (i=0;i<NoPointsX;i++)
	{
		for (j=0;j<2*NoPointsY-1;j++)
		{
			//dsYhDy
			if (j==0)	//边部流线		边界条件sY=0
				dsYhDy[i][j] = 2 * (sY[i][0] * thick[i][0] - 0 * thick[i][0]) / (cY[i][1] - cY[i][0]);
			else if (j==2*NoPointsY-2)	//边部流线		边界条件sY=0
				dsYhDy[i][j] = 2 * (0 * thick[i][2 * NoPointsY - 2] - sY[i][2 * NoPointsY - 2] * thick[i][2 * NoPointsY - 2]) / (cY[i][2 * NoPointsY - 2] - cY[i][2 * NoPointsY - 3]);	//系数越大，相当于流线越靠近边界，Sy的结果越趋近于0
			else if (j == NoPointsY - 1)	//边部流线		边界条件sY=0
				dsYhDy[i][j] = 0;	//中心，(sY[i][j+1]*thick[i][j+1]-sY[i][j]*thick[i][j])/(cY[i][j+1]-cY[i][j]);	//0;
			else if (j < NoPointsY - 1)
				dsYhDy[i][j] = (sY[i][j] * thick[i][j] - sY[i][j-1] * thick[i][j-1]) / (cY[i][j] - cY[i][j-1]);
			else	//中部流线
				dsYhDy[i][j]=(sY[i][j+1]*thick[i][j+1]-sY[i][j]*thick[i][j])/(cY[i][j+1]-cY[i][j]);

			//dcerXYhDx
			if (i==0)	//入口
				dcerXYhDx[i][j]=(sXY[1][j]*thick[1][j]-sXY[0][j]*thick[0][j])/(cX[1][j]-cX[0][j]);
			else if (i==NoPointsX-1)	//出口
				dcerXYhDx[i][j]=(sXY[i][j]*thick[i][j]-sXY[i-1][j]*thick[i-1][j])/(cX[i][j]-cX[i-1][j]);
			else
				dcerXYhDx[i][j]=(sXY[i+1][j]*thick[i+1][j]-sXY[i][j]*thick[i][j])/(cX[i+1][j]-cX[i][j]);

			//横向合力
			totalForceLateral[i][j]=dsYhDy[i][j]+dcerXYhDx[i][j]+2*fricY[i][j]+pressure[i][j]*dthkDy[i][j];
			if (i != 0 && i != NoPointsX-1)
				FLmax=max(FLmax, fabs(totalForceLateral[i][j]));
		}
	}
}

void CStripModel::solveMatrix()
{
	int i,j;
	double  tmp;

	const int nXT=2*(NoPointsX-2)*(NoPointsY-1)+(NoPointsX-1)*(2*NoPointsY-1)+ 2*(2*NoPointsY-1) + 2*NB_ALL+5;	//未知数总数ry:2*(NoPointsX-2)*(NoPointsY-1);	p:(NoPointsX-1)*(2*NoPointsY-1);	pline:2*NoPointsY-1;	c:1;	dh:2*NoPointsY-1;	StrsR2RUP:NB_ALL;	StrsR2RUP:NB_ALL;	m_flt:2;	seita0:2;
	const int nXr=2*(NoPointsX-2)*(NoPointsY-1);
	const int nXp = (NoPointsX - 1)*(2 * NoPointsY - 1);
	const int nXc = 1;
	const int nXpl = 2 * NoPointsY - 1;
	const int nXh = 2 * NoPointsY - 1;
	const int nXq1 = NB_ALL;
	const int nXq2 = NB_ALL;
	const int nXs = 2;
	const int nXf = 2;

	Eigen::SparseMatrix<double> M_A(nXT, nXT);								//Eigen::Matrix<double, nXT, nXT> M_A;
	M_A.reserve(Eigen::VectorXi::Constant(nXT, nXpl + nXq1 + nXq2 + nXh));				//保留内存，提高矩阵建立速度nXpl + nXq1 + nXq2 + nXh
	Eigen::VectorXd V_b(nXT), V_x(nXT);											//Eigen::Matrix<double, nXT, 1> V_b;
	//M_A.setZero();
	V_b.setZero();

	//差分距离
	double dx[NoPointsX][2 * NoPointsY - 1];
	double dy[NoPointsX][2 * NoPointsY - 1];
	for (j=0;j< 2 * NoPointsY - 1;j++)
	{
		dx[0][j]=cX[1][j]-cX[0][j];
		for (i=1;i<NoPointsX;i++)
			dx[i][j]=cX[i][j]-cX[i-1][j];
	}
	for (i = 0; i < NoPointsX; i++)
	{
		dy[i][0] = cY[i][1] - cY[i][0];
		dy[i][2 * NoPointsY - 2] = cY[i][2 * NoPointsY - 2] - cY[i][2 * NoPointsY - 3];
		for (j = 1; j < 2 * NoPointsY - 2; j++)
		{
			if (j < NoPointsY - 1)
			{
				dy[i][j] = cY[i][j + 1] - cY[i][j];
			}
			else
			{
				dy[i][j] = cY[i][j] - cY[i][j - 1];
			}
		}
	}

	//横向平衡方程
	double a1,a2,a3,a4,a5;
	double c1,c2,c3,c4;
	int jt;
	for (i = 1; i < NoPointsX - 1; i++)
	{
		for (j = 1; j < NoPointsY; j++)
		{
			int n, np;

			np = nXr + (i - 1)*(2 * NoPointsY - 1) + NoPointsY - 1 + j;	//点i、j对应的轧制力p的序号


			n = (i - 1)*(2 * NoPointsY - 2) + NoPointsY - 1 + j - 1;	//点i、j对应的横向位移r的序号


			a1 = Ks[i + 1][NoPointsY - 1 + j] * vX[i + 1][NoPointsY - 1 + j] * thick[i + 1][NoPointsY - 1 + j] / eH[i + 1][NoPointsY - 1 + j] / (T3(dx[i + 1][NoPointsY - 1 + j]));
			a2 = Ks[i + 1][NoPointsY - 1 + j] * vX[i][NoPointsY - 1 + j] * thick[i + 1][NoPointsY - 1 + j] / eH[i + 1][NoPointsY - 1 + j] / (T2(dx[i + 1][NoPointsY - 1 + j])*dx[i][NoPointsY - 1 + j]);
			a3 = Ks[i][NoPointsY - 1 + j] * vX[i][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j] / (dx[i + 1][NoPointsY - 1 + j] * T2(dx[i][NoPointsY - 1 + j]));
			a4 = Ks[i][NoPointsY - 1 + j] * vX[i - 1][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j] / (dx[i + 1][NoPointsY - 1 + j] * dx[i][NoPointsY - 1 + j] * dx[i - 1][NoPointsY - 1 + j]);

			if (pressure[i][NoPointsY - 1 + j] <= 0)
				tmp = 0;
			else
				tmp = min(fricCoef, fabs(Ks0[i][NoPointsY - 1 + j] / pressure[i][NoPointsY - 1 + j]));
			//连续摩擦函数
			if (vs[i][NoPointsY - 1 + j] > 1e-6)
				a5 = 2 * tmp*sqrt(1 + pow(dthkDy[i][NoPointsY - 1 + j], 2) / 4)*vX[i][NoPointsY - 1 + j] * pressure[i][NoPointsY - 1 + j] / vs[i][NoPointsY - 1 + j] / dx[i][NoPointsY - 1 + j] * 2.0*atan(vs[i][NoPointsY - 1 + j] / vsMax) / PI;
			else		//避免因网格划分，造成vs过小而引起计算失效
				a5 = 2 * tmp*sqrt(1 + pow(dthkDy[i][NoPointsY - 1 + j], 2) / 4)*vX[i][NoPointsY - 1 + j] * pressure[i][NoPointsY - 1 + j] / dx[i][NoPointsY - 1 + j] * 2.0 / vsMax / PI;

			if (j == NoPointsY - 1)
			{
				jt = j - 1;
			}
			else
			{
				jt = j;
			}
			c1 = 4 * Ks[i][NoPointsY - 1 + jt + 1] * vX[i][NoPointsY - 1 + jt + 1] * thick[i][NoPointsY - 1 + jt + 1] / eH[i][NoPointsY - 1 + jt + 1] / (T2(dy[i][NoPointsY - 1 + jt + 1])*dx[i][NoPointsY - 1 + jt + 1]);
			c2 = 4 * Ks[i][NoPointsY - 1 + jt + 1] * vX[i][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + jt + 1] / eH[i][NoPointsY - 1 + jt + 1] / (T2(dy[i][NoPointsY - 1 + jt + 1])*dx[i][NoPointsY - 1 + j]);
			c3 = 4 * Ks[i][NoPointsY - 1 + j] * vX[i][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j] / (dy[i][NoPointsY - 1 + jt + 1] * dy[i][NoPointsY - 1 + j] * dx[i][NoPointsY - 1 + j]);
			c4 = 4 * Ks[i][NoPointsY - 1 + j] * vX[i][NoPointsY - 1 + j - 1] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j] / (dy[i][NoPointsY - 1 + jt + 1] * dy[i][NoPointsY - 1 + j] * dx[i][NoPointsY - 1 + j - 1]);

			//rY
			if (j == 1)	//中线
			{
				if (i == 1)
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j			//r(0)=r(-1)=0
				}
				else  if (i == 2)
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j			//r(0)=0
				}
				else if (i == NoPointsX - 2)
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n) = -(a2 + a3 + a5) - (c2 + c3);										//i,		j			//r(i+1)=r(i)
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
				}
				else
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
				}
			}
			else if (j == NoPointsY - 1)	//边部
			{
				if (i == 1)
				{
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - 2 * c3;								//i,		j			//r(0)=r(-1)=0
					M_A.insert(n, n - 1) = 2 * c4;																//i,		j-1
				}
				else  if (i == 2)
				{
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - 2 * c3;								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + 2 * c3;		//i-1,	j			//r(0)=0
					M_A.insert(n, n - 1) = 2 * c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -2 * c4;									//i-1,	j-1
				}
				else if (i == NoPointsX - 2)
				{
					M_A.insert(n, n) = -(a2 + a3 + a5) - 2 * c3;										//i,		j			//r(i+1)=r(i)
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + 2 * c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n - 1) = 2 * c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -2 * c4;									//i-1,	j-1
				}
				else
				{
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - 2 * c3;								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + 2 * c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n - 1) = 2 * c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -2 * c4;									//i-1,	j-1
				}
			}
			else	//中间
			{
				if (i == 1)
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j			//r(0)=r(-1)=0
					M_A.insert(n, n - 1) = c4;																//i,		j-1
				}
				else  if (i == 2)
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j			//r(0)=0
					M_A.insert(n, n - 1) = c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c4;									//i-1,	j-1
				}
				else if (i == NoPointsX - 2)
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n) = -(a2 + a3 + a5) - (c2 + c3);										//i,		j			//r(i+1)=r(i)
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n - 1) = c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c4;									//i-1,	j-1
				}
				else
				{
					M_A.insert(n, n + 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n - 1) = c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c4;									//i-1,	j-1
				}
			}

			//P
			if (j == NoPointsY - 1)
			{
				M_A.insert(n, np) = 2 * thick[i][NoPointsY - 1 + j] * kPres2sZ[i][NoPointsY - 1 + j] / dy[i][NoPointsY - 1 + j] + dthkDy[i][NoPointsY - 1 + j];
			}
			else
			{
				M_A.insert(n, np) = thick[i][NoPointsY - 1 + j] * kPres2sZ[i][NoPointsY - 1 + j] / dy[i][NoPointsY - 1 + j + 1] + dthkDy[i][NoPointsY - 1 + j];
				M_A.insert(n, np + 1) = -thick[i][NoPointsY - 1 + j + 1] * kPres2sZ[i][NoPointsY - 1 + j + 1] / dy[i][NoPointsY - 1 + j + 1];
			}
			////P	//关联中心
			//if (j == NoPointsY - 1)
			//{
			//	M_A.insert(n, np) = 2 * thick[i][NoPointsY - 1 + j] * kPres2sZ[i][NoPointsY - 1 + j] / dy[i][NoPointsY - 1 + j] + dthkDy[i][NoPointsY - 1 + j];
			//}
			//else
			//{
			//	M_A.insert(n, np - 1) = thick[i][NoPointsY - 1 + j - 1] * kPres2sZ[i][NoPointsY - 1 + j - 1] / dy[i][NoPointsY - 1 + j] + dthkDy[i][NoPointsY - 1 + j - 1];
			//	M_A.insert(n, np) = -thick[i][NoPointsY - 1 + j] * kPres2sZ[i][NoPointsY - 1 + j] / dy[i][NoPointsY - 1 + j];
			//}
			//b
			if (j == NoPointsY - 1)	//边界条件 sY=0
				tmp = 2 * 2 * (0 - Ks[i][NoPointsY - 1 + j] * erX[i][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j]) / dy[i][NoPointsY - 1 + j];
			else
				tmp = 2 * (Ks[i][NoPointsY - 1 + j + 1] * erX[i][NoPointsY - 1 + j + 1] * thick[i][NoPointsY - 1 + j + 1] / eH[i][NoPointsY - 1 + j + 1] - Ks[i][NoPointsY - 1 + j] * erX[i][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j]) / dy[i][NoPointsY - 1 + j + 1];

			V_b(n) = -(Ks[i + 1][NoPointsY - 1 + j] * dvXDy[i + 1][NoPointsY - 1 + j] * thick[i + 1][NoPointsY - 1 + j] / eH[i + 1][NoPointsY - 1 + j] - Ks[i][NoPointsY - 1 + j] * dvXDy[i][NoPointsY - 1 + j] * thick[i][NoPointsY - 1 + j] / eH[i][NoPointsY - 1 + j]) / dx[i + 1][NoPointsY - 1 + j] - tmp;

			//半轧件
			np = nXr + (i - 1)*(2 * NoPointsY - 1) + NoPointsY - 1 - j;	//点i、j对应的轧制力p的序号


			n = (i - 1)*(2 * NoPointsY - 2) + NoPointsY - 1 - j;	//点i、j对应的横向位移r的序号


			a1 = Ks[i + 1][NoPointsY - 1 - j] * vX[i + 1][NoPointsY - 1 - j] * thick[i + 1][NoPointsY - 1 - j] / eH[i + 1][NoPointsY - 1 - j] / (T3(dx[i + 1][NoPointsY - 1 - j]));
			a2 = Ks[i + 1][NoPointsY - 1 - j] * vX[i][NoPointsY - 1 - j] * thick[i + 1][NoPointsY - 1 - j] / eH[i + 1][NoPointsY - 1 - j] / (T2(dx[i + 1][NoPointsY - 1 - j])*dx[i][NoPointsY - 1 - j]);
			a3 = Ks[i][NoPointsY - 1 - j] * vX[i][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j] / (dx[i + 1][NoPointsY - 1 - j] * T2(dx[i][NoPointsY - 1 - j]));
			a4 = Ks[i][NoPointsY - 1 - j] * vX[i - 1][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j] / (dx[i + 1][NoPointsY - 1 - j] * dx[i][NoPointsY - 1 - j] * dx[i - 1][NoPointsY - 1 - j]);

			if (pressure[i][NoPointsY - 1 - j] <= 0)
				tmp = 0;
			else
				tmp = min(fricCoef, fabs(Ks0[i][NoPointsY - 1 - j] / pressure[i][NoPointsY - 1 - j]));
			//连续摩擦函数
			if (vs[i][NoPointsY - 1 - j] > 1e-6)
				a5 = 2 * tmp*sqrt(1 + pow(dthkDy[i][NoPointsY - 1 - j], 2) / 4)*vX[i][NoPointsY - 1 - j] * pressure[i][NoPointsY - 1 - j] / vs[i][NoPointsY - 1 - j] / dx[i][NoPointsY - 1 - j] * 2.0*atan(vs[i][NoPointsY - 1 - j] / vsMax) / PI;
			else		//避免因网格划分，造成vs过小而引起计算失效
				a5 = 2 * tmp*sqrt(1 + pow(dthkDy[i][NoPointsY - 1 - j], 2) / 4)*vX[i][NoPointsY - 1 - j] * pressure[i][NoPointsY - 1 - j] / dx[i][NoPointsY - 1 - j] * 2.0 / vsMax / PI;

			if (j == NoPointsY - 1)
			{
				jt = j - 1;
			}
			else
			{
				jt = j;
			}
			c1 = 4 * Ks[i][NoPointsY - 1 - (jt + 1)] * vX[i][NoPointsY - 1 - (jt + 1)] * thick[i][NoPointsY - 1 - (jt + 1)] / eH[i][NoPointsY - 1 - (jt + 1)] / (T2(dy[i][NoPointsY - 1 - (jt + 1)])*dx[i][NoPointsY - 1 - (jt + 1)]);
			c2 = 4 * Ks[i][NoPointsY - 1 - (jt + 1)] * vX[i][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - (jt + 1)] / eH[i][NoPointsY - 1 - (jt + 1)] / (T2(dy[i][NoPointsY - 1 - (jt + 1)])*dx[i][NoPointsY - 1 - j]);
			c3 = 4 * Ks[i][NoPointsY - 1 - j] * vX[i][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j] / (dy[i][NoPointsY - 1 - (jt + 1)] * dy[i][NoPointsY - 1 - j] * dx[i][NoPointsY - 1 - j]);
			c4 = 4 * Ks[i][NoPointsY - 1 - j] * vX[i][NoPointsY - 1 - (j - 1)] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j] / (dy[i][NoPointsY - 1 - (jt + 1)] * dy[i][NoPointsY - 1 - j] * dx[i][NoPointsY - 1 - (j - 1)]);

			//rY
			if (j == 1)	//中线
			{
				if (i == 1)
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j			//r(0)=r(-1)=0
				}
				else  if (i == 2)
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j			//r(0)=0
				}
				else if (i == NoPointsX - 2)
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n) = -(a2 + a3 + a5) - (c2 + c3);										//i,		j			//r(i+1)=r(i)
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
				}
				else
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
				}
			}
			else if (j == NoPointsY - 1)	//边部
			{
				if (i == 1)
				{
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - 2 * c3;								//i,		j			//r(0)=r(-1)=0
					M_A.insert(n, n + 1) = 2 * c4;																//i,		j-1
				}
				else  if (i == 2)
				{
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - 2 * c3;								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + 2 * c3;		//i-1,	j			//r(0)=0
					M_A.insert(n, n + 1) = 2 * c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -2 * c4;									//i-1,	j-1
				}
				else if (i == NoPointsX - 2)
				{
					M_A.insert(n, n) = -(a2 + a3 + a5) - 2 * c3;										//i,		j			//r(i+1)=r(i)
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + 2 * c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n + 1) = 2 * c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -2 * c4;									//i-1,	j-1
				}
				else
				{
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - 2 * c3;								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + 2 * c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n + 1) = 2 * c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -2 * c4;									//i-1,	j-1
				}
			}
			else	//中间
			{
				if (i == 1)
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j			//r(0)=r(-1)=0
					M_A.insert(n, n + 1) = c4;																//i,		j-1
				}
				else  if (i == 2)
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j			//r(0)=0
					M_A.insert(n, n + 1) = c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c4;									//i-1,	j-1
				}
				else if (i == NoPointsX - 2)
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n) = -(a2 + a3 + a5) - (c2 + c3);										//i,		j			//r(i+1)=r(i)
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n + 1) = c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c4;									//i-1,	j-1
				}
				else
				{
					M_A.insert(n, n - 1) = c1;																//i,		j+1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) - 1) = -c1;									//i-1,	j+1
					M_A.insert(n, n + 1 * 2 * (NoPointsY - 1)) = a1;										//i+1,	j
					M_A.insert(n, n) = -(a1 + a2 + a3 + a5) - (c2 + c3);								//i,		j
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1)) = a2 + a3 + a4 + a5 + c2 + c3;		//i-1,	j
					M_A.insert(n, n - 2 * 2 * (NoPointsY - 1)) = -a4;										//i-2,	j
					M_A.insert(n, n + 1) = c4;																//i,		j-1
					M_A.insert(n, n - 1 * 2 * (NoPointsY - 1) + 1) = -c4;									//i-1,	j-1
				}
			}

			//P//相反数
			if (j == NoPointsY - 1)
			{
				M_A.insert(n, np) = -(2 * thick[i][NoPointsY - 1 - j] * kPres2sZ[i][NoPointsY - 1 - j] / dy[i][NoPointsY - 1 - j] - dthkDy[i][NoPointsY - 1 - j]);
			}
			else
			{
				M_A.insert(n, np) = -(thick[i][NoPointsY - 1 - j] * kPres2sZ[i][NoPointsY - 1 - j] / dy[i][NoPointsY - 1 - (j + 1)] - dthkDy[i][NoPointsY - 1 - j]);
				M_A.insert(n, np - 1) = thick[i][NoPointsY - 1 - (j + 1)] * kPres2sZ[i][NoPointsY - 1 - (j + 1)] / dy[i][NoPointsY - 1 - (j + 1)];
			}
			////P	//关联中心
			//if (j == NoPointsY - 1)
			//{
			//	M_A.insert(n, np) = -(2 * thick[i][NoPointsY - 1 - j] * kPres2sZ[i][NoPointsY - 1 - j] / dy[i][NoPointsY - 1 - j] - dthkDy[i][NoPointsY - 1 - j]);
			//}
			//else
			//{
			//	M_A.insert(n, np + 1) = -(thick[i][NoPointsY - 1 - (j - 1)] * kPres2sZ[i][NoPointsY - 1 - (j - 1)] / dy[i][NoPointsY - 1 - j] - dthkDy[i][NoPointsY - 1 - (j - 1)]);
			//	M_A.insert(n, np) = thick[i][NoPointsY - 1 - j] * kPres2sZ[i][NoPointsY - 1 - j] / dy[i][NoPointsY - 1 - j];
			//}
			//b
			if (j == NoPointsY - 1)	//边界条件 sY=0
				tmp = 2 * 2 * (0 - Ks[i][NoPointsY - 1 - j] * erX[i][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j]) / dy[i][NoPointsY - 1 - j];
			else
				tmp = 2 * (Ks[i][NoPointsY - 1 - (j + 1)] * erX[i][NoPointsY - 1 - (j + 1)] * thick[i][NoPointsY - 1 - (j + 1)] / eH[i][NoPointsY - 1 - (j + 1)] - Ks[i][NoPointsY - 1 - j] * erX[i][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j]) / dy[i][NoPointsY - 1 - (j + 1)];

			V_b(n) = -(Ks[i + 1][NoPointsY - 1 - j] * dvXDy[i + 1][NoPointsY - 1 - j] * thick[i + 1][NoPointsY - 1 - j] / eH[i + 1][NoPointsY - 1 - j] - Ks[i][NoPointsY - 1 - j] * dvXDy[i][NoPointsY - 1 - j] * thick[i][NoPointsY - 1 - j] / eH[i][NoPointsY - 1 - j]) / dx[i + 1][NoPointsY - 1 - j] + tmp;
			//if (j < NoPointsY - 1)//关联中线轧制力
			//{
			//	if (j == 0)
			//	{
			//		M_A.insert(n, np) = 2 * thick[i][j] * kPres2sZ[i][j] / dy[i][j + 1] + dthkDy[i][j];
			//	}
			//	else
			//	{
			//		M_A.insert(n, np + 1) = -(thick[i][j + 1] * kPres2sZ[i][j + 1] / dy[i][j + 1] + dthkDy[i][j + 1]);
			//		M_A.insert(n, np) = thick[i][j] * kPres2sZ[i][j] / dy[i][j + 1];
			//	}
			//}
			//else if (j > NoPointsY - 1)
			//{
			//	if (j == 2 * NoPointsY - 2)
			//	{
			//		M_A.insert(n, np) = 2 * thick[i][j] * kPres2sZ[i][j] / dy[i][j] + dthkDy[i][j];
			//	}
			//	else
			//	{
			//		M_A.insert(n, np - 1) = thick[i][j - 1] * kPres2sZ[i][j - 1] / dy[i][j] + dthkDy[i][j - 1];
			//		M_A.insert(n, np) = -thick[i][j] * kPres2sZ[i][j] / dy[i][j];
			//	}
			//}
		}
	}

	//纵向平衡方程
	double b1,b2,b3,b4;
	double d1,d2,d3,d4;
	for (i = 1; i < NoPointsX - 1; i++)
	{
		for (j = 0; j < NoPointsY; j++)
		{
			int nr, np;	//点i、j对应的横向位移r的序号

			nr = (i - 1) * 2 * (NoPointsY - 1) + (NoPointsY - 1) + j - 1;

			np = nXr + (i - 1)*(2 * NoPointsY - 1) + (NoPointsY - 1) + j;	//点i、j对应的轧制力p的序号
			if (j != 0)
			{
				//P
				M_A.insert(np, np) = thick[i][(NoPointsY - 1) + j] * kPres2sZ[i][(NoPointsY - 1) + j] / dx[i + 1][(NoPointsY - 1) + j];
				M_A.insert(np, np + (2 * NoPointsY - 1)) = -thick[i + 1][(NoPointsY - 1) + j] * kPres2sZ[i + 1][(NoPointsY - 1) + j] / dx[i + 1][(NoPointsY - 1) + j] + 2 * cFricX[i + 1][(NoPointsY - 1) + j] + dthkDx[i + 1][(NoPointsY - 1) + j];
				//b
				if (j == NoPointsY - 1)	//边界条件 sXY=0
					tmp = 2 * (0 - Ks[i + 1][(NoPointsY - 1) + j] * dvXDy[i + 1][(NoPointsY - 1) + j] * thick[i + 1][(NoPointsY - 1) + j] / eH[i + 1][(NoPointsY - 1) + j]) / dy[i + 1][(NoPointsY - 1) + j];
				else
					tmp = (Ks[i + 1][(NoPointsY - 1) + j + 1] * dvXDy[i + 1][(NoPointsY - 1) + j + 1] * thick[i + 1][(NoPointsY - 1) + j + 1] / eH[i + 1][(NoPointsY - 1) + j + 1] - Ks[i + 1][(NoPointsY - 1) + j] * dvXDy[i + 1][(NoPointsY - 1) + j] * thick[i + 1][(NoPointsY - 1) + j] / eH[i + 1][(NoPointsY - 1) + j]) / dy[i + 1][(NoPointsY - 1) + j + 1];

				V_b(np) = -4 * (Ks[i + 1][(NoPointsY - 1) + j] * erX[i + 1][(NoPointsY - 1) + j] * thick[i + 1][(NoPointsY - 1) + j] / eH[i + 1][(NoPointsY - 1) + j] - Ks[i][(NoPointsY - 1) + j] * erX[i][(NoPointsY - 1) + j] * thick[i][(NoPointsY - 1) + j] / eH[i][(NoPointsY - 1) + j]) / dx[i + 1][(NoPointsY - 1) + j] - tmp;
			}
			
			//ry
			if (j == NoPointsY - 1)
				jt = j - 1;
			else
				jt = j;
			b1 = Ks[i + 1][(NoPointsY - 1) + jt + 1] * vX[i + 1][(NoPointsY - 1) + jt + 1] * thick[i + 1][(NoPointsY - 1) + jt + 1] / eH[i + 1][(NoPointsY - 1) + jt + 1] / (dy[i + 1][(NoPointsY - 1) + jt + 1] * T2(dx[i + 1][(NoPointsY - 1) + jt + 1]));
			b2 = Ks[i + 1][(NoPointsY - 1) + jt + 1] * vX[i][(NoPointsY - 1) + jt + 1] * thick[i + 1][(NoPointsY - 1) + jt + 1] / eH[i + 1][(NoPointsY - 1) + jt + 1] / (dy[i + 1][(NoPointsY - 1) + jt + 1] * dx[i + 1][(NoPointsY - 1) + jt + 1] * dx[i][(NoPointsY - 1) + jt + 1]);
			b3 = Ks[i + 1][(NoPointsY - 1) + j] * vX[i + 1][(NoPointsY - 1) + j] * thick[i + 1][(NoPointsY - 1) + j] / eH[i + 1][(NoPointsY - 1) + j] / (dy[i + 1][(NoPointsY - 1) + jt + 1] * T2(dx[i + 1][(NoPointsY - 1) + j]));
			b4 = Ks[i + 1][(NoPointsY - 1) + j] * vX[i][(NoPointsY - 1) + j] * thick[i + 1][(NoPointsY - 1) + j] / eH[i + 1][(NoPointsY - 1) + j] / (dy[i + 1][(NoPointsY - 1) + jt + 1] * dx[i + 1][(NoPointsY - 1) + j] * dx[i][(NoPointsY - 1) + j]);
			if (j == 0)
				jt = 1;
			else
				jt = j;
			d1 = 2 * Ks[i + 1][(NoPointsY - 1) + jt] * vX[i + 1][(NoPointsY - 1) + jt] * thick[i + 1][(NoPointsY - 1) + jt] / eH[i + 1][(NoPointsY - 1) + jt] / (T2(dx[i + 1][(NoPointsY - 1) + jt])*dy[i + 1][(NoPointsY - 1) + jt]);
			d2 = 2 * Ks[i + 1][(NoPointsY - 1) + jt] * vX[i + 1][(NoPointsY - 1) + jt - 1] * thick[i + 1][(NoPointsY - 1) + jt] / eH[i + 1][(NoPointsY - 1) + jt] / (dx[i + 1][(NoPointsY - 1) + jt] * dx[i + 1][(NoPointsY - 1) + jt - 1] * dy[i + 1][(NoPointsY - 1) + jt]);
			d3 = 2 * Ks[i][(NoPointsY - 1) + jt] * vX[i][(NoPointsY - 1) + jt] * thick[i][(NoPointsY - 1) + jt] / eH[i][(NoPointsY - 1) + jt] / (dx[i + 1][(NoPointsY - 1) + jt] * dx[i][(NoPointsY - 1) + jt] * dy[i][(NoPointsY - 1) + jt]);
			d4 = 2 * Ks[i][(NoPointsY - 1) + jt] * vX[i][(NoPointsY - 1) + jt - 1] * thick[i][(NoPointsY - 1) + jt] / eH[i][(NoPointsY - 1) + jt] / (dx[i + 1][(NoPointsY - 1) + jt] * dx[i][(NoPointsY - 1) + jt - 1] * dy[i][(NoPointsY - 1) + jt]);

			if (i == 1)	//入口
			{
				if (j == 0)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = b1 + d1;	//i+1, j+1
					M_A.insert(np, nr + 1) = -b1 - b2 - d1 - d3;	//i, j+1
				}
				else	if (j == 1)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = b1;	//i+1, j+1
					M_A.insert(np, nr + 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
				}
				else if (j == NoPointsY - 1)	//边界
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -2 * b3 + d1;	//i+1, j
					M_A.insert(np, nr) = 2 * (b3 + b4) - d1 - d3;	//i, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr - 1) = d2 + d4;	//i, j-1
				}
				else	//中间
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = b1;	//i+1, j+1
					M_A.insert(np, nr + 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr - 1) = d2 + d4;	//i, j-1
				}
			}
			else if (i == NoPointsX - 2)	//出口
			{
				if (j == 0)	//中心
				{
					M_A.insert(np, nr + 1) = -b2 - d3;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = b2 + d3;	//i-1, j+1
				}
				else	if (j == 1)	//中心
				{
					M_A.insert(np, nr + 1) = -b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = b2;	//i-1, j+1
					M_A.insert(np, nr) = b4 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
				}
				else if (j == NoPointsY - 1)	//边界
				{
					M_A.insert(np, nr) = 2 * b4 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -2 * b4 + d3;	//i-1, j
					M_A.insert(np, nr - 1) = d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = -d4;	//i-1, j-1
				}
				else	//中间
				{
					M_A.insert(np, nr + 1) = -b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = b2;	//i-1, j+1
					M_A.insert(np, nr) = b4 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
					M_A.insert(np, nr - 1) = d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = -d4;	//i-1, j-1
				}
			}
			else	//中间
			{
				if (j == 0)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = b1 + d1;	//i+1, j+1
					M_A.insert(np, nr + 1) = -b1 - b2 - d1 - d3;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = b2 + d3;	//i-1, j+1
				}
				else	if (j == 1)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = b1;	//i+1, j+1
					M_A.insert(np, nr + 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = b2;	//i-1, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
				}
				else if (j == NoPointsY - 1)	//边界
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -2 * b3 + d1;	//i+1, j
					M_A.insert(np, nr) = 2 * (b3 + b4) - d1 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -2 * b4 + d3;	//i-1, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr - 1) = d2 + d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = -d4;	//i-1, j-1
				}
				else	//中间
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = b1;	//i+1, j+1
					M_A.insert(np, nr + 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = b2;	//i-1, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr - 1) = d2 + d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = -d4;	//i-1, j-1
				}
			}


			nr = (i - 1) * 2 * (NoPointsY - 1) + (NoPointsY - 1) - j;

			np = nXr + (i - 1)*(2 * NoPointsY - 1) + (NoPointsY - 1) - j;	//点i、j对应的轧制力p的序号
			//P
			if (j != 0)
			{
				M_A.insert(np, np) = thick[i][(NoPointsY - 1) - j] * kPres2sZ[i][(NoPointsY - 1) - j] / dx[i + 1][(NoPointsY - 1) - j];
				M_A.insert(np, np + (2 * NoPointsY - 1)) = -thick[i + 1][(NoPointsY - 1) - j] * kPres2sZ[i + 1][(NoPointsY - 1) - j] / dx[i + 1][(NoPointsY - 1) - j] + 2 * cFricX[i + 1][(NoPointsY - 1) - j] + dthkDx[i + 1][(NoPointsY - 1) - j];
				//b
				if (j == NoPointsY - 1)	//边界条件 sXY=0
					tmp = 2 * (0 - Ks[i + 1][(NoPointsY - 1) - j] * dvXDy[i + 1][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j]) / dy[i + 1][(NoPointsY - 1) - j];
				else
					tmp = (Ks[i + 1][(NoPointsY - 1) - (j + 1)] * dvXDy[i + 1][(NoPointsY - 1) - (j + 1)] * thick[i + 1][(NoPointsY - 1) - (j + 1)] / eH[i + 1][(NoPointsY - 1) - (j + 1)] - Ks[i + 1][(NoPointsY - 1) - j] * dvXDy[i + 1][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j]) / dy[i + 1][(NoPointsY - 1) - (j + 1)];

				V_b(np) = -4 * (Ks[i + 1][(NoPointsY - 1) - j] * erX[i + 1][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j] - Ks[i][(NoPointsY - 1) - j] * erX[i][(NoPointsY - 1) - j] * thick[i][(NoPointsY - 1) - j] / eH[i][(NoPointsY - 1) - j]) / dx[i + 1][(NoPointsY - 1) - j] + tmp;
			}
			else
			{
				M_A.insert(np, np) = 2*thick[i][(NoPointsY - 1) - j] * kPres2sZ[i][(NoPointsY - 1) - j] / dx[i + 1][(NoPointsY - 1) - j];
				M_A.insert(np, np + (2 * NoPointsY - 1)) = 2*(-thick[i + 1][(NoPointsY - 1) - j] * kPres2sZ[i + 1][(NoPointsY - 1) - j] / dx[i + 1][(NoPointsY - 1) - j] + 2 * cFricX[i + 1][(NoPointsY - 1) - j] + dthkDx[i + 1][(NoPointsY - 1) - j]);
				//b
				tmp = (Ks[i + 1][(NoPointsY - 1) - (j + 1)] * dvXDy[i + 1][(NoPointsY - 1) - (j + 1)] * thick[i + 1][(NoPointsY - 1) - (j + 1)] / eH[i + 1][(NoPointsY - 1) - (j + 1)] - Ks[i + 1][(NoPointsY - 1) - j] * dvXDy[i + 1][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j]) / dy[i + 1][(NoPointsY - 1) - (j + 1)];

				V_b(np) = 2*(-4 * (Ks[i + 1][(NoPointsY - 1) - j] * erX[i + 1][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j] - Ks[i][(NoPointsY - 1) - j] * erX[i][(NoPointsY - 1) - j] * thick[i][(NoPointsY - 1) - j] / eH[i][(NoPointsY - 1) - j]) / dx[i + 1][(NoPointsY - 1) - j] + tmp);
			}
			//ry 相反数
			if (j == NoPointsY - 1)
				jt = j - 1;
			else
				jt = j;
			b1 = Ks[i + 1][(NoPointsY - 1) - (jt + 1)] * vX[i + 1][(NoPointsY - 1) - (jt + 1)] * thick[i + 1][(NoPointsY - 1) - (jt + 1)] / eH[i + 1][(NoPointsY - 1) - (jt + 1)] / (dy[i + 1][(NoPointsY - 1) - (jt + 1)] * T2(dx[i + 1][(NoPointsY - 1) - (jt + 1)]));
			b2 = Ks[i + 1][(NoPointsY - 1) - (jt + 1)] * vX[i][(NoPointsY - 1) - (jt + 1)] * thick[i + 1][(NoPointsY - 1) - (jt + 1)] / eH[i + 1][(NoPointsY - 1) - (jt + 1)] / (dy[i + 1][(NoPointsY - 1) - (jt + 1)] * dx[i + 1][(NoPointsY - 1) - (jt + 1)] * dx[i][(NoPointsY - 1) - (jt + 1)]);
			b3 = Ks[i + 1][(NoPointsY - 1) - j] * vX[i + 1][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j] / (dy[i + 1][(NoPointsY - 1) - (jt + 1)] * T2(dx[i + 1][(NoPointsY - 1) - j]));
			b4 = Ks[i + 1][(NoPointsY - 1) - j] * vX[i][(NoPointsY - 1) - j] * thick[i + 1][(NoPointsY - 1) - j] / eH[i + 1][(NoPointsY - 1) - j] / (dy[i + 1][(NoPointsY - 1) - (jt + 1)] * dx[i + 1][(NoPointsY - 1) - j] * dx[i][(NoPointsY - 1) - j]);
			if (j == 0)
				jt = 1;
			else
				jt = j;
			d1 = 2 * Ks[i + 1][(NoPointsY - 1) - jt] * vX[i + 1][(NoPointsY - 1) - jt] * thick[i + 1][(NoPointsY - 1) - jt] / eH[i + 1][(NoPointsY - 1) - jt] / (T2(dx[i + 1][(NoPointsY - 1) - jt])*dy[i + 1][(NoPointsY - 1) - jt]);
			d2 = 2 * Ks[i + 1][(NoPointsY - 1) - jt] * vX[i + 1][(NoPointsY - 1) - (jt - 1)] * thick[i + 1][(NoPointsY - 1) - jt] / eH[i + 1][(NoPointsY - 1) - jt] / (dx[i + 1][(NoPointsY - 1) - jt] * dx[i + 1][(NoPointsY - 1) - (jt - 1)] * dy[i + 1][(NoPointsY - 1) - jt]);
			d3 = 2 * Ks[i][(NoPointsY - 1) - jt] * vX[i][(NoPointsY - 1) - jt] * thick[i][(NoPointsY - 1) - jt] / eH[i][(NoPointsY - 1) - jt] / (dx[i + 1][(NoPointsY - 1) - jt] * dx[i][(NoPointsY - 1) - jt] * dy[i][(NoPointsY - 1) - jt]);
			d4 = 2 * Ks[i][(NoPointsY - 1) - jt] * vX[i][(NoPointsY - 1) - (jt - 1)] * thick[i][(NoPointsY - 1) - jt] / eH[i][(NoPointsY - 1) - jt] / (dx[i + 1][(NoPointsY - 1) - jt] * dx[i][(NoPointsY - 1) - (jt - 1)] * dy[i][(NoPointsY - 1) - jt]);

			b1 = -b1;
			b2 = -b2;
			b3 = -b3;
			b4 = -b4;

			d1 = -d1;
			d2 = -d2;
			d3 = -d3;
			d4 = -d4;

			if (i == 1)	//入口
			{
				if (j == 0)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = b1 + d1;	//i+1, j+1
					M_A.insert(np, nr - 1) = -b1 - b2 - d1 - d3;	//i, j+1
				}
				else	if (j == 1)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = b1;	//i+1, j+1
					M_A.insert(np, nr - 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
				}
				else if (j == NoPointsY - 1)	//边界
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -2 * b3 + d1;	//i+1, j
					M_A.insert(np, nr) = 2 * (b3 + b4) - d1 - d3;	//i, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr + 1) = d2 + d4;	//i, j-1
				}
				else	//中间
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = b1;	//i+1, j+1
					M_A.insert(np, nr - 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr + 1) = d2 + d4;	//i, j-1
				}
			}
			else if (i == NoPointsX - 2)	//出口
			{
				if (j == 0)	//中心
				{
					M_A.insert(np, nr - 1) = -b2 - d3;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = b2 + d3;	//i-1, j+1
				}
				else	if (j == 1)	//中心
				{
					M_A.insert(np, nr - 1) = -b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = b2;	//i-1, j+1
					M_A.insert(np, nr) = b4 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
				}
				else if (j == NoPointsY - 1)	//边界
				{
					M_A.insert(np, nr) = 2 * b4 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -2 * b4 + d3;	//i-1, j
					M_A.insert(np, nr + 1) = d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = -d4;	//i-1, j-1
				}
				else	//中间
				{
					M_A.insert(np, nr - 1) = -b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = b2;	//i-1, j+1
					M_A.insert(np, nr) = b4 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
					M_A.insert(np, nr + 1) = d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = -d4;	//i-1, j-1
				}
			}
			else	//中间
			{
				if (j == 0)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = b1 + d1;	//i+1, j+1
					M_A.insert(np, nr - 1) = -b1 - b2 - d1 - d3;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = b2 + d3;	//i-1, j+1
				}
				else	if (j == 1)	//中心
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = b1;	//i+1, j+1
					M_A.insert(np, nr - 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = b2;	//i-1, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
				}
				else if (j == NoPointsY - 1)	//边界
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -2 * b3 + d1;	//i+1, j
					M_A.insert(np, nr) = 2 * (b3 + b4) - d1 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -2 * b4 + d3;	//i-1, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr + 1) = d2 + d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = -d4;	//i-1, j-1
				}
				else	//中间
				{
					M_A.insert(np, nr + 2 * (NoPointsY - 1) - 1) = b1;	//i+1, j+1
					M_A.insert(np, nr - 1) = -b1 - b2;	//i, j+1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) - 1) = b2;	//i-1, j+1
					M_A.insert(np, nr + 2 * (NoPointsY - 1)) = -b3 + d1;	//i+1, j
					M_A.insert(np, nr) = b3 + b4 - d1 - d3;	//i, j
					M_A.insert(np, nr - 2 * (NoPointsY - 1)) = -b4 + d3;	//i-1, j
					M_A.insert(np, nr + 2 * (NoPointsY - 1) + 1) = -d2;	//i+1, j-1
					M_A.insert(np, nr + 1) = d2 + d4;	//i, j-1
					M_A.insert(np, nr - 2 * (NoPointsY - 1) + 1) = -d4;	//i-1, j-1
				}
			}
		}
	}

	//出口张力
	i=NoPointsX-1;
	double kT;
	int nc = nXr + nXp;		//c对应的序号
	V_b(nXr+nXp)=0;

	for (j = 0; j < NoPointsY; j++)
	{
		double Etmp;
		int n;		//点i、j对应的横向位移r的序号
		int np;		//点i、j对应的轧制力p的序号
		int nh;		//j处dh对应的序号
		Etmp = A_E[(NoPointsY - 1) + j] / (1 - poissonNumber * poissonNumber);

		n = nXr - 2 * (NoPointsY - 1) + (NoPointsY - 1) + j - 1;

		np = nXr + nXp - (2 * NoPointsY - 1) + (NoPointsY - 1) + j;

		nh = nXr + nXp + nXpl + 1 + (NoPointsY - 1) + j;		//j处dh对应的序号

		kT = speedIn[(NoPointsY - 1) + j] / speedOutAvg * thickIn[(NoPointsY - 1) + j] / thickOutMid / (1 - T2(drYDy0[NoPointsX - 1][(NoPointsY - 1) + j])) / (1 - T2(dh[(NoPointsY - 1) + j] * 1e-3 / thickOutMid));
		//位移系数
		if (j == 0)
		{
			M_A.insert(np, n + 1) = Etmp * kT / dy[0][(NoPointsY - 1) + j + 1];				//i, j+1			边界条件
		}
		else if (j == 1)
		{
			M_A.insert(np, n) = Etmp * kT / dy[0][(NoPointsY - 1) + j];					//i, j
		}
		else
		{
			M_A.insert(np, n) = Etmp * kT / dy[0][(NoPointsY - 1) + j];				//i, j
			M_A.insert(np, n - 1) = -Etmp * kT / dy[0][(NoPointsY - 1) + j];		//i, j-1
		}

		if (j != 0)
		{
			M_A.insert(np, np) = kPres2sZ[i][(NoPointsY - 1) + j];		//p
			M_A.insert(np, nh) = Etmp * kT / thickOutMid * 1e-3;		//dh,mm2m
			M_A.insert(np, nc) = 1;		//c

			V_b(np) = -alph[NoPointsX - 1][(NoPointsY - 1) + j] + Etmp * (kT - 1) - tensionOutAvg;

			M_A.insert(nc, np) = kPres2sZ[i][(NoPointsY - 1) + j] * thickOut[(NoPointsY - 1) + j] * dY1[(NoPointsY - 1) + j];		//p

			V_b(nc) += (-alph[NoPointsX - 1][(NoPointsY - 1) + j] - tensionOutAvg)*thickOut[(NoPointsY - 1) + j] * dY1[(NoPointsY - 1) + j];
		}


		Etmp = A_E[(NoPointsY - 1) - j] / (1 - poissonNumber * poissonNumber);

		n = nXr - 2 * (NoPointsY - 1) + (NoPointsY - 1) - j;

		np = nXr + nXp - (2 * NoPointsY - 1) + (NoPointsY - 1) - j;
		
		nh = nXr + nXp + nXpl + 1 + (NoPointsY - 1) - j;		//j处dh对应的序号

		kT = speedIn[(NoPointsY - 1) - j] / speedOutAvg * thickIn[(NoPointsY - 1) - j] / thickOutMid / (1 - T2(drYDy0[NoPointsX - 1][(NoPointsY - 1) - j])) / (1 - T2(dh[(NoPointsY - 1) - j] * 1e-3 / thickOutMid));
		//位移系数
		if (j == 0)
		{
			M_A.insert(np, n - 1) = -Etmp * kT / dy[0][(NoPointsY - 1) - (j + 1)];				//i, j+1			边界条件
		}
		else if (j == 1)
		{
			M_A.insert(np, n) = -Etmp * kT / dy[0][(NoPointsY - 1) - j];					//i, j
		}
		else
		{
			M_A.insert(np, n) = -Etmp * kT / dy[0][(NoPointsY - 1) - j];				//i, j
			M_A.insert(np, n + 1) = Etmp * kT / dy[0][(NoPointsY - 1) - j];		//i, j-1
		}

		if (j != 0) 
		{
			M_A.insert(np, np) = kPres2sZ[i][(NoPointsY - 1) - j];		//p
			M_A.insert(np, nh) = Etmp * kT / thickOutMid * 1e-3;		//dh,mm2m
			M_A.insert(np, nc) = 1;		//c

			V_b(np) = -alph[NoPointsX - 1][(NoPointsY - 1) - j] + Etmp * (kT - 1) - tensionOutAvg;

			M_A.insert(nc, np) = kPres2sZ[i][(NoPointsY - 1) - j] * thickOut[(NoPointsY - 1) - j] * dY1[(NoPointsY - 1) - j];		//p

			V_b(nc) += (-alph[NoPointsX - 1][(NoPointsY - 1) - j] - tensionOutAvg)*thickOut[(NoPointsY - 1) - j] * dY1[(NoPointsY - 1) - j];
		}
		else
		{
			M_A.insert(np, np) = 2*kPres2sZ[i][(NoPointsY - 1) - j];		//p
			M_A.insert(np, nh) = 2*Etmp * kT / thickOutMid * 1e-3;		//dh,mm2m
			M_A.insert(np, nc) = 2*1;		//c

			V_b(np) = 2*(-alph[NoPointsX - 1][(NoPointsY - 1) - j] + Etmp * (kT - 1) - tensionOutAvg);

			M_A.insert(nc, np) = kPres2sZ[i][(NoPointsY - 1) - j] * thickOut[(NoPointsY - 1) - j] * dY1[(NoPointsY - 1) - j];		//p

			V_b(nc) += (-alph[NoPointsX - 1][(NoPointsY - 1) - j] - tensionOutAvg)*thickOut[(NoPointsY - 1) - j] * dY1[(NoPointsY - 1) - j];
		}
	}

	//线轧制力方程
	for (j = 0; j < 2 * NoPointsY - 1; j++)
	{
		int npl = nXr + nXp + 1 + j;		//点j对应的方程的序号
		for (i = 1; i < NoPointsX; i++)
		{
			int np = nXr + (i - 1)*(2 * NoPointsY - 1) + j;		////点i、j对应的轧制力p的序号
			M_A.insert(npl, np) = dX[i][j];		//pl
		}
		M_A.insert(npl, npl) = -1;		//pl
		V_b(npl) = -pressure[0][j]*dX[0][j];
	}

	//出口断面方程
	double e1;
	for (j = 0; j < 2 * NoPointsY - 1; j++)
	{

		int n = nXr + nXp + 1 + nXpl + j;		//点j对应的方程的序号
		int nh = nXr + nXp + 1 + nXpl + j;		//j处dh对应的序号
		//p
		for (i = 0; i < 2 * NoPointsY - 1; i++)
		{
			int npl = nXr + nXp + 1 + i;		//点j对应的方程的序号
			//
			e1 = -1e-3* (2*Array_flex_p_s[j][i] + Array_flat_p[j][i] - Array_flat_p_0[i]);
			M_A.insert(n, npl) = e1 * dY[NoPointsX - 1][i];
			
			//for (int l = 1; l < NoPointsX; l++)
			//{
			//	int np = nXr + (l - 1)*NoPointsY + i;	//点l、i对应的轧制力p的序号
			//	/*if (i == 0)
			//	{
			//		if (l == NoPointsX - 1)
			//		{
			//			M_A.insert(n, np) = -2 * 1e-3* (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l][i + 1] - cY[l][i]) / 2;
			//		}
			//		else
			//		{
			//			M_A.insert(n, np) = -2 * 1e-3* (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l + 1][i] - cX[l - 1][i]) / 2 * (cY[l][i + 1] - cY[l][i]) / 2;
			//		}
			//	}
			//	else if(i == NoPointsY-1)
			//	{
			//		if (l == NoPointsX - 1)
			//		{
			//			M_A.insert(n, np) = -2 * 1e-3* (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l][i] - cX[l - 1][i]) / 2 * ((cY[l][i] - cY[l][i - 1]) / 2 + stripWidth/2 - cY[l][i]);
			//		}
			//		else
			//		{
			//			M_A.insert(n, np) = -2 * 1e-3* (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l + 1][i] - cX[l - 1][i]) / 2 * ((cY[l][i] - cY[l][i - 1]) / 2 + stripWidth / 2 - cY[l][i]);
			//		}
			//	}
			//	else
			//	{
			//		if (l == NoPointsX - 1)
			//		{
			//			M_A.insert(n, np) = -2 * 1e-3* (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l][i + 1] - cY[l][i - 1]) / 2;
			//		}
			//		else
			//		{
			//			M_A.insert(n, np) = -2 * 1e-3* (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l + 1][i] - cX[l - 1][i]) / 2 * (cY[l][i + 1] - cY[l][i - 1]) / 2;
			//		}
			//	}	*/
			//	M_A.insert(n, np) = e1 * dX[l][i] * dY[l][i];
			//}
			////补充入口轧制力引入的系数
			//int l = 1;
			//int np = nXr + (l - 1)*NoPointsY + i;	//点l、i对应的轧制力p的序号
			//if (i == 0)
			//{
			//	M_A.insert(n, np) += -2 * 1e-3* (kPres2sZ[l][i] * thick[l][i] - (2 * cFricX[l][i] + dthkDx[l][i])*(cX[l][i] - cX[l - 1][i])) / kPres2sZ[l - 1][i] / thick[l - 1][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l - 1][i + 1] - cY[l - 1][i]) / 2;
			//	V_b(n) += 2 * 1e-3*(alph[l][i] * thick[l][i] - alph[l - 1][i] * thick[l - 1][i] - (cX[l][i] - cX[l - 1][i])*dcerXYhDy[l][i]) / kPres2sZ[l - 1][i] / thick[l - 1][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l - 1][i + 1] - cY[l - 1][i]) / 2;
			//}
			//else if (i == NoPointsY - 1)
			//{
			//	M_A.insert(n, np) += -2 * 1e-3* (kPres2sZ[l][i] * thick[l][i] - (2 * cFricX[l][i] + dthkDx[l][i])*(cX[l][i] - cX[l - 1][i])) / kPres2sZ[l - 1][i] / thick[l - 1][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i])* (cX[l][i] - cX[l - 1][i]) / 2 * ((cY[l - 1][i] - cY[l - 1][i - 1]) / 2 + stripWidth / 2 - cY[l - 1][i]);
			//	V_b(n) += 2 * 1e-3*(alph[l][i] * thick[l][i] - alph[l - 1][i] * thick[l - 1][i] - (cX[l][i] - cX[l - 1][i])*dcerXYhDy[l][i]) / kPres2sZ[l - 1][i] / thick[l - 1][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i])* (cX[l][i] - cX[l - 1][i]) / 2 * ((cY[l - 1][i] - cY[l - 1][i - 1]) / 2 + stripWidth / 2 - cY[l - 1][i]);
			//}
			//else
			//{
			//	M_A.insert(n, np) += -2 * 1e-3* (kPres2sZ[l][i] * thick[l][i] - (2 * cFricX[l][i] + dthkDx[l][i])*(cX[l][i] - cX[l - 1][i])) / kPres2sZ[l - 1][i] / thick[l - 1][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l - 1][i + 1] - cY[l - 1][i - 1]) / 2;
			//	V_b(n) += 2 * 1e-3*(alph[l][i] * thick[l][i] - alph[l - 1][i] * thick[l - 1][i] - (cX[l][i] - cX[l - 1][i])*dcerXYhDy[l][i]) / kPres2sZ[l - 1][i] / thick[l - 1][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l - 1][i + 1] - cY[l - 1][i - 1]) / 2;
			//}
			//采用上次迭代的入口轧制力
			//int l = 1;
			///*if (i == 0)
			//{
			//	V_b(n) += 2 * 1e-3*pressure[0][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l - 1][i + 1] - cY[l - 1][i]) / 2;
			//}
			//else if (i == NoPointsY - 1)
			//{
			//	V_b(n) += 2 * 1e-3*pressure[0][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l][i] - cX[l - 1][i]) / 2 * ((cY[l - 1][i] - cY[l - 1][i - 1]) / 2 + stripWidth / 2 - cY[l - 1][i]);
			//}
			//else
			//{
			//	V_b(n) += 2 * 1e-3*pressure[0][i] * (Array_flex_p_s[NoPointsY + j][i] + Array_flat_p[NoPointsY + j][i] - Array_flat_p[NoPointsY][i])* (cX[l][i] - cX[l - 1][i]) / 2 * (cY[l - 1][i + 1] - cY[l - 1][i - 1]) / 2;
			//}*/
			//V_b(n) += -e1 * pressure[0][i] * dX[l-1][i] * dY[l-1][i];
		}
		//dh
		M_A.insert(n, nh) = 1;
		//q_up
		for (int l = 0; l < NB_ALL; l++)
		{
			int nq = nXr + nXp + nXpl + nXh + l + 1;		//l处q对应的序号
			M_A.insert(n, nq) = Array_flex_q_s_up[j][l]*flagContactUp[l] * dx_Roll[l];
		}
		//q_dn
		for (int l = 0; l < NB_ALL; l++)
		{
			int nq = nXr + nXp + nXpl + nXh + nXq1 + l + 3;		//l处q对应的序号
			M_A.insert(n, nq) = Array_flex_q_s_dn[j][l] * flagContactDn[l] * dx_Roll[l];
		}

		V_b(n) += Yw_Fb_S_UP[j] + Yw_Fb_S_DN[j] - (m_Prof_Wr_S_UP[j] - m_Prof_Wr_R_UP_0) + (m_Prof_Wr_S_DN[j] - m_Prof_Wr_R_DN_0);
	}

	//辊系变形协调方程,力平衡方程，弯矩平衡方程
	//上辊系
	for (i = 0; i < NB_ALL + 2; i++)
	{
		int n = nXr + nXp + nXpl + nXh + i + 1;	//方程序号
		//p
		if (i < NB_ALL)
		{
			for (j = 0; j < 2*NoPointsY-1; j++)
			{
				int npl = nXr + nXp + 1 + j;		//线轧制力的序号
				M_A.insert(n, npl) = -1e-3* Array_flex_p_w[i][j] * dY[NoPointsX-1][j];
				//for (int l = 1; l < NoPointsX; l++)
				//{
				//	int np = nXr + (l - 1)*NoPointsY + j;	//点l、j对应的轧制力p的序号
				//	/*if (j == 0)
				//	{
				//		if (l == NoPointsX - 1)
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3 * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j]) / 2;
				//		}
				//		else
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l + 1][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j]) / 2;
				//		}
				//	}
				//	else if (j == NoPointsY - 1)
				//	{
				//		if (l == NoPointsX - 1)
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j]* (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l][j] - cY[l][j - 1]) / 2 + stripWidth/2 - cY[l][j]);
				//		}
				//		else
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l + 1][j] - cX[l - 1][j]) / 2 * ((cY[l][j] - cY[l][j - 1]) / 2 + stripWidth / 2 - cY[l][j]);
				//		}
				//	}
				//	else
				//	{
				//		if (l == NoPointsX - 1)
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j - 1]) / 2;
				//		}
				//		else
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l + 1][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j - 1]) / 2;
				//		}
				//	}*/
				//	M_A.insert(n, np) = -1e-3* Array_flex_p_w[i][j] * dX[l][j] * dY[l][j];
				//}
				////补充入口轧制力引入的系数
				//int l = 1;
				//int np = nXr + (l - 1)*NoPointsY + j;	//点l、j对应的轧制力p的序号
				//if (j == 0)
				//{
				//	M_A.insert(n, np) += -1 * 1e-3* (kPres2sZ[l][j] * thick[l][j] - (2 * cFricX[l][j] + dthkDx[l][j])*(cX[l][j] - cX[l - 1][j])) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j]) / 2;
				//	V_b(n) += 1e-3*(alph[l][j] * thick[l][j] - alph[l - 1][j] * thick[l - 1][j] - (cX[l][j] - cX[l - 1][j])*dcerXYhDy[l][j]) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j]) / 2;
				//}
				//else if (j == NoPointsY - 1)
				//{
				//	M_A.insert(n, np) += -1 * 1e-3* (kPres2sZ[l][j] * thick[l][j] - (2 * cFricX[l][j] + dthkDx[l][j])*(cX[l][j] - cX[l - 1][j])) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l - 1][j] - cY[l - 1][j - 1]) / 2 + stripWidth / 2 - cY[l-1][j]);
				//	V_b(n) += 1e-3*(alph[l][j] * thick[l][j] - alph[l - 1][j] * thick[l - 1][j] - (cX[l][j] - cX[l - 1][j])*dcerXYhDy[l][j]) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l - 1][j] - cY[l - 1][j - 1]) / 2 + stripWidth / 2 - cY[l - 1][j]);
				//}
				//else
				//{
				//	M_A.insert(n, np) += -1 * 1e-3* (kPres2sZ[l][j] * thick[l][j] - (2 * cFricX[l][j] + dthkDx[l][j])*(cX[l][j] - cX[l - 1][j])) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j - 1]) / 2;
				//	V_b(n) += 1e-3*(alph[l][j] * thick[l][j] - alph[l - 1][j] * thick[l - 1][j] - (cX[l][j] - cX[l - 1][j])*dcerXYhDy[l][j]) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j - 1]) / 2;
				//}
				//用上次迭代的入口pressure
				//int l = 1;
				///*if (j == 0)
				//{
				//	V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j]) / 2;
				//}
				//else if (j == NoPointsY - 1)
				//{
				//	V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l - 1][j] - cY[l - 1][j - 1]) / 2 + stripWidth / 2 - cY[l - 1][j]);
				//}
				//else
				//{
				//	V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j - 1]) / 2;
				//}*/
				//V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * dX[l-1][j] * dY[l-1][j];
			}
		}
		//q,seita0,mflt
		for (j = 0; j < NB_ALL + 2; j++)
		{
			int nq = nXr + nXp + nXpl + nXh + j + 1;	//变量序号
			if (i < NB_ALL)
			{
				if (j < NB_ALL)
				{
					M_A.insert(n, nq) = flagContactUp[j] * (Array_flex_q_b_up[i][j] + Array_flex_q_w_up[i][j])*dx_Roll[j];
					if (i == j)
					{
						M_A.insert(n, nq) += aFlatUp[j];
					}
				}
				else if (j == NB_ALL)
				{
					M_A.insert(n, nq) = -x_Roll[i];
				}
				else
				{
					M_A.insert(n, nq) = -1;
				}
				V_b[n] = /*Yw_p_W[i] + */Yw_Fb_W_UP[i] - Yb_Fd_UP[i] - bFlatUp[i] + (m_Prof_Wr_R_UP[i] - m_Prof_Wr_R_UP_0) + (m_Prof_Br_UP[i] - (m_Prof_Br_UP[NB_ALL / 2] + m_Prof_Br_UP[NB_ALL / 2 - 1]) / 2);
			}
			else if (i == NB_ALL)
			{
				if (j < NB_ALL)
				{
					M_A.insert(n, nq) = flagContactUp[j] * dx_Roll[j];
				}
				V_b[n] = (rollingForce + 2 * bendingForce)*1e-3;
			}
			else
			{
				if (j < NB_ALL)
				{
					M_A.insert(n, nq) = flagContactUp[j] * x_Roll[j] * dx_Roll[j];
				}
			}
		}
	}
	//下辊系
	for (i = 0; i < NB_ALL + 2; i++)
	{
		int n = nXr + nXp + nXpl + nXh + nXq1 + i + 3;	//方程序号
		//p
		if (i < NB_ALL)
		{
			for (j = 0; j < 2 * NoPointsY - 1; j++)
			{
				int npl = nXr + nXp + 1 + j;		//线轧制力的序号
				M_A.insert(n, npl) = -1e-3* Array_flex_p_w[i][j] * dY[NoPointsX - 1][j];
				//for (int l = 1; l < NoPointsX; l++)
				//{
				//	int np = nXr + (l - 1)*NoPointsY + j;	//点l、j对应的轧制力p的序号
				//	/*if (j == 0)
				//	{
				//		if (l == NoPointsX - 1)
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3 * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j]) / 2;
				//		}
				//		else
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l + 1][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j]) / 2;
				//		}
				//	}
				//	else if (j == NoPointsY - 1)
				//	{
				//		if (l == NoPointsX - 1)
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j]* (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l][j] - cY[l][j - 1]) / 2 + stripWidth/2 - cY[l][j]);
				//		}
				//		else
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l + 1][j] - cX[l - 1][j]) / 2 * ((cY[l][j] - cY[l][j - 1]) / 2 + stripWidth / 2 - cY[l][j]);
				//		}
				//	}
				//	else
				//	{
				//		if (l == NoPointsX - 1)
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j - 1]) / 2;
				//		}
				//		else
				//		{
				//			M_A.insert(n, np) = -1 * 1e-3* Array_flex_p_w[i][j] * (cX[l + 1][j] - cX[l - 1][j]) / 2 * (cY[l][j + 1] - cY[l][j - 1]) / 2;
				//		}
				//	}*/
				//	M_A.insert(n, np) = -1e-3* Array_flex_p_w[i][j] * dX[l][j] * dY[l][j];
				//}
				////补充入口轧制力引入的系数
				//int l = 1;
				//int np = nXr + (l - 1)*NoPointsY + j;	//点l、j对应的轧制力p的序号
				//if (j == 0)
				//{
				//	M_A.insert(n, np) += -1 * 1e-3* (kPres2sZ[l][j] * thick[l][j] - (2 * cFricX[l][j] + dthkDx[l][j])*(cX[l][j] - cX[l - 1][j])) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j]) / 2;
				//	V_b(n) += 1e-3*(alph[l][j] * thick[l][j] - alph[l - 1][j] * thick[l - 1][j] - (cX[l][j] - cX[l - 1][j])*dcerXYhDy[l][j]) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j]) / 2;
				//}
				//else if (j == NoPointsY - 1)
				//{
				//	M_A.insert(n, np) += -1 * 1e-3* (kPres2sZ[l][j] * thick[l][j] - (2 * cFricX[l][j] + dthkDx[l][j])*(cX[l][j] - cX[l - 1][j])) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l - 1][j] - cY[l - 1][j - 1]) / 2 + stripWidth / 2 - cY[l-1][j]);
				//	V_b(n) += 1e-3*(alph[l][j] * thick[l][j] - alph[l - 1][j] * thick[l - 1][j] - (cX[l][j] - cX[l - 1][j])*dcerXYhDy[l][j]) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l - 1][j] - cY[l - 1][j - 1]) / 2 + stripWidth / 2 - cY[l - 1][j]);
				//}
				//else
				//{
				//	M_A.insert(n, np) += -1 * 1e-3* (kPres2sZ[l][j] * thick[l][j] - (2 * cFricX[l][j] + dthkDx[l][j])*(cX[l][j] - cX[l - 1][j])) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j - 1]) / 2;
				//	V_b(n) += 1e-3*(alph[l][j] * thick[l][j] - alph[l - 1][j] * thick[l - 1][j] - (cX[l][j] - cX[l - 1][j])*dcerXYhDy[l][j]) / kPres2sZ[l - 1][j] / thick[l - 1][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j - 1]) / 2;
				//}
				//用上次迭代的入口pressure
				//int l = 1;
				///*if (j == 0)
				//{
				//	V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j]) / 2;
				//}
				//else if (j == NoPointsY - 1)
				//{
				//	V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * ((cY[l - 1][j] - cY[l - 1][j - 1]) / 2 + stripWidth / 2 - cY[l - 1][j]);
				//}
				//else
				//{
				//	V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * (cX[l][j] - cX[l - 1][j]) / 2 * (cY[l - 1][j + 1] - cY[l - 1][j - 1]) / 2;
				//}*/
				//V_b(n) += 1e-3*pressure[0][j] * Array_flex_p_w[i][j] * dX[l-1][j] * dY[l-1][j];
			}
		}
		//q,seita0,mflt
		for (j = 0; j < NB_ALL + 2; j++)
		{
			int nq = nXr + nXp + nXpl + nXh + nXq1 + j + 3;	//变量序号
			if (i < NB_ALL)
			{
				if (j < NB_ALL)
				{
					M_A.insert(n, nq) = flagContactDn[j] * (Array_flex_q_b_dn[i][j] + Array_flex_q_w_dn[i][j])*dx_Roll[j];
					if (i == j)
					{
						M_A.insert(n, nq) += aFlatDn[j];
					}
				}
				else if (j == NB_ALL)
				{
					M_A.insert(n, nq) = x_Roll[i];
				}
				else
				{
					M_A.insert(n, nq) = -1;
				}
				V_b[n] = /*Yw_p_W[i] + */Yw_Fb_W_DN[i] - Yb_Fd_DN[i] - bFlatDn[i] - (m_Prof_Wr_R_DN[i] - m_Prof_Wr_R_DN_0) - (m_Prof_Br_DN[i] - (m_Prof_Br_DN[NB_ALL / 2] + m_Prof_Br_DN[NB_ALL / 2 - 1]) / 2);
			}
			else if (i == NB_ALL)
			{
				if (j < NB_ALL)
				{
					M_A.insert(n, nq) = flagContactDn[j] * dx_Roll[j];
				}
				V_b[n] = (rollingForce + 2 * bendingForce)*1e-3;
			}
			else
			{
				if (j < NB_ALL)
				{
					M_A.insert(n, nq) = flagContactDn[j] * x_Roll[j] * dx_Roll[j];
				}
			}
		}
	}

	//输出
	//FILE *fp_w;
	//fp_w = fopen(".\\1.Result\\Matrix.csv", "a");
	//for (i=0;i<nXT;i++)
	//{
	//	for (j=0;j<nXT;j++)
	//		fprintf(fp_w, "%f, ", M_A.coeffRef(i,j));
	//	fprintf(fp_w, "%f, ", V_b(i));
	//	fprintf(fp_w, "\n");
	//}

	////输出
	///*FILE *fp_w;
	//fp_w = fopen(".\\1.Result\\Matrix.csv", "a");
	//for (i = 0; i < nXT; i++)
	//{
	//	fprintf(fp_w, "%d,  ", i);
	//	for (j = 0; j < nXT; j++)
	//		fprintf(fp_w, "%.8e, ", M_A.coeffRef(i, j));
	//	fprintf(fp_w, "%.8e, ", V_b(i));
	//	fprintf(fp_w, "\n");
	//}*/
	//fprintf(fp_w, "\n");
	//时间测试
	/*clock_t start,finish;
	double totaltime;
	start=clock();*/

	//稀疏直接法
	//SuperLU：0.005s；			SparseLU：0.1s,  VS2010结果；
	Eigen::SuperLU<Eigen::SparseMatrix<double>> solver(M_A); 
	V_x = solver.solve(V_b); 

	//稀疏迭代法	0.2s，	可设置求解精度
	//Eigen::BiCGSTAB<Eigen::SparseMatrix<double>, Eigen::IncompleteLUT<double>> solver;	
	//solver.compute(M_A);
	//V_x = solver.solve(V_b);
	//std::cout << "#iterations:     " << solver.iterations() << std::endl;
	//std::cout << "estimated error: " << solver.error()      << std::endl;
	//cout<<V_x<<endl;

	//非稀疏矩阵直接求解
	//fullPivLu_8s；	partialPivLu_2s；	householderQr_4s； colPivHouseholderQr_7s；	fullPivHouseholderQr失败；	llt、ldlt误差大；	JacobiSVD超慢
	//V_x = M_A.partialPivLu_2s().solve(V_b);
	//cout<<V_x<<endl;

	//时间测试
	//finish=clock();
	//totaltime=(double)(finish-start)/CLOCKS_PER_SEC;
	//cout<<"\n求解矩阵的时间为"<<totaltime<<"秒！"<<endl;

	//输出结果
	int nCount=0;
	for (i=1;i<NoPointsX;i++)
	{
		for (j=0;j<2*NoPointsY-1;j++)
		{
			if (j == NoPointsY - 1)
				continue;
			if ( i == NoPointsX-1)
				rYUpdate[i][j]=rYUpdate[i-1][j];
			else
			{
				rYUpdate[i][j]=V_x(nCount);
				nCount++;
			}
		}
	}

	for (i=1;i<NoPointsX;i++)
	{
		for (j=0;j<2*NoPointsY-1;j++)
		{
			pressureUpdate[i][j]=V_x(nCount);
			nCount++;
		}
	}
	i=1;
	for (j=0;j< 2 * NoPointsY - 1;j++)
		pressureUpdate[i-1][j]=(((kPres2sZ[i][j]*pressureUpdate[i][j]+alph[i][j])*thick[i][j]-(cX[i][j]-cX[i-1][j])*(dcerXYhDy[i][j]+(2*cFricX[i][j]+dthkDx[i][j])*pressureUpdate[i][j]))/thick[i-1][j]-alph[i-1][j])/kPres2sZ[i-1][j];


	nCount++;


	for (j = 0; j < 2 * NoPointsY - 1; j++)
	{
		pressureLineUpdate[j] = V_x(nCount);
		nCount++;
	}


	for (i = 0; i < 2 * NoPointsY - 1; i++)
	{
		dhUpdate[i] = V_x(nCount);
		nCount++;
	}


	for (i = 0; i < NB_ALL; i++)
	{
		StrsR2RUpUpdate[i] = V_x(nCount);
		flagContactUp_Old[i] = flagContactUp[i];
		if (StrsR2RUpUpdate[i] <= 0)
		{
			flagContactUp[i] = 0;
		}
		else
		{
			flagContactUp[i] = 1;
		}
		nCount++;
	}

	seita0_UP = V_x(nCount++);

	m_flt_UP = V_x(nCount++);

	for (i = 0; i < NB_ALL; i++)
	{
		StrsR2RDnUpdate[i] = V_x(nCount);
		flagContactDn_Old[i] = flagContactDn[i];
		if (StrsR2RDnUpdate[i] <= 0)
		{
			flagContactDn[i] = 0;
		}
		else
		{
			flagContactDn[i] = 1;
		}
		nCount++;
	}

	seita0_DN = V_x(nCount++);

	m_flt_DN = V_x(nCount);

	//宽度方向轧制力分布，以及总轧制力
	RF_Cal=0;
	for (j=0;j< 2 * NoPointsY - 1;j++)
	{
		for (i=0;i<NoPointsX;i++)
		{
			RF_Cal += pressureUpdate[i][j] * dX[i][j] * dY[i][j];		//需要更准确的x方向积分
		}
	}

	//system("pause");
}



