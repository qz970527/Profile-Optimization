// 定义StripModel中的函数
#include <fstream>
#include <sstream>

#include "stdafx.h"
#include "StripModel.h"
#include<time.h>
using namespace std;

void CStripModel::Initial(int stdNo)
{
	standNo=stdNo;
	//--------------输入轧件参数--------------//
	ChambLen = 200*1e-3;
	youngsModulus=0.8e11;		//		pa
	poissonNumber=0.3;
	fricCoef = 0.3;
	
	/// 默认带钢宽度
	double A_stripWidth[NoStand] = { 1.8, 1.8, 1.8, 1.8, 1.8, 1.8, 1.8 };

	// 尝试从配置文件读取带钢宽度
	std::ifstream configFile("config_width.txt");
	if (configFile.is_open()) {
		for (int i = 0; i < NoStand && configFile >> A_stripWidth[i]; i++) {
			// 读取每个机架的宽度
		}
		configFile.close();
		std::cout << "已从 config_width.txt 读取带钢宽度配置: ";
		for (int i = 0; i < NoStand; i++) {
			std::cout << A_stripWidth[i] << " ";
		}
		std::cout << std::endl;
	}
	else {
		std::cout << "未找到 config_width.txt，使用默认带钢宽度" << std::endl;
	}




	int A_iFlagKs[NoStand]={2, 2, 1, 1, 0, 0, 0};
	double A_youngsModulus[NoStand]={0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3};
	double A_dTemp[NoStand]= { 55, 50, 45, 40, 35, 30, 25 };	//{55, 50, 45, 40, 35, 30, 25};
	//double A_dTemp[NoStand]={20, 25, 30, 40, 45, 50, 55};
	double A_rollSpeed[NoStand]= {1.21, 2.34,	3.87,	5.38,	7.00,	8.43,	9.44 };	//{2, 3, 4, 5, 6, 7, 8};	//轧辊速度	m/s{0.9,	1.6,	2.4,	3.5,	4.7,	6.2,	7.3};
	double A_brRadius[NoStand]= { 0.790,	0.790,	 0.790,	 0.790,	0.790,	0.790,	0.790 };	//轧辊半径	m	{0.703,	0.767,	0.763,	0.761,	0.729,	0.713,	0.726};
	double A_wrRadius[NoStand]= { 0.423,	0.423,	0.423,	0.35,	0.35,	0.35,	0.35 };	//轧辊半径	m	{0.398,	0.384,	0.381,	0.375,	0.333,	0.314,	0.342};
	//double A_stripWidth[NoStand] = { 1.6,  1.6, 1.6,  1.6,  1.6,  1.6, 1.6 };	//带宽 m  { 1.0,  1.0, 1.0,  1.0,  1.0,  1.0, 1.0 };{ 1.1,  1.1, 1.1,  1.1,  1.1,  1.1, 1.1 };{ 1.2,  1.2, 1.2,  1.2,  1.2,  1.2, 1.2 };{ 1.3,  1.3, 1.3,  1.3,  1.3,  1.3, 1.3 }; { 1.4,  1.4, 1.4,  1.4,  1.4,  1.4, 1.4 };{ 1.5,  1.5, 1.5,  1.5,  1.5,  1.5, 1.5 };{ 1.6,  1.6, 1.6,  1.6,  1.6,  1.6, 1.6 };
	double A_dW[NoStand]={0, 0, 0, 0, 0, 0, 0};		//半宽展
	double A_rollingForce[NoStand]= { 1900,	1750,	1870,	1520,	1360,	1140,	1050 }; //总轧制力	{1900,	1850,	1770,	1520,	1360,	1140,	1020} ;单位吨{ 2194.6,	2020.7,	1913.8,	1762.5,	1487.9,	1270.1,	1059.6 }  //{ 1900,	1750,	1870,	1520,	1360,	1140,	1050 };
	double A_thickInMid[NoStand]= { 38, 18.696, 9.9316, 6.2238,4.439, 3.4607, 2.8935 };//	{43.27,	23.37,	13.35,	8.59,	5.92,	4.4,	3.37};		{ 42.5,	21.6,	12.6,	8.35,	5.75,	4.25,	3.02,};//按涟钢数据修改
	double A_thickOutMid[NoStand]= { 18.696, 9.9316, 6.2238, 4.439, 3.4607,	2.8935, 2.605 };//{23.37,	13.35,	8.59,	5.92,	4.4,	3.37, 2.87};	{ 21.6,	12.6,	8.35,	5.75,	4.25,	3.02,	2.67};//按涟钢数据修改
	double A_tensionInAvg[NoStand]= { 0, 13,15,18,	28,	30,	32 };	//入口张力均值 {0,	6.43,	7.03,	8.03,	10,	12.3,	13.7} ;
	double A_tensionOutAvg[NoStand]= { 13,	15,18,	28,	30,	32, 0 };	//出口张力均值 {6.43,	7.03,	8.03,	10,	12.3,	13.7, 0};
	double A_C2in[NoStand]= { 600, 0, 0, 0, 0, 0, 0 }; 		//入口二次凸度 {600, 0, 0, 0, 0, 0, 0}; 
	double A_C4in[NoStand]= { 150, 0, 0, 0, 0, 0, 0 };			//{150, 0, 0, 0, 0, 0, 0};
	double A_EDin[NoStand]={0, 0, 0, 0, 0, 0, 0};
	double A_C2out[NoStand]={0, 0, 0, 0, 0, 0, 80};
	double A_C4out[NoStand]={0, 0, 0, 0, 0, 0, 45};
	double A_EDout[NoStand]={0, 0, 0, 0, 0, 0, 50};
	double A_egdeLen[NoStand]={0};//{0, 90, 70, 60, 50, 40, 40};	 //边降范围
	double A_f2In[NoStand]={0, 0, 0, 0, 0, 0, 0}; 		//入口平坦度 
	double A_f4In[NoStand]={0, 0, 0, 0, 0, 0, 0}; 
	double A_shiftPos[NoStand]= { -20,-20,-20,0,10,10,20 };		//{-150,	-139,	-78.19,	-24.48,	-114.73,	118.13,	-116.24};{ -40,-30,-10,10,20,20,20 }
	double A_deviation[NoStand] = { 0,0,0,0,0,0,0 };		//{-150,	-139,	-78.19,	-24.48,	-114.73,	118.13,	-116.24};
	double A_bendingForce[NoStand]= { 60, 55, 40,40,42,	40,	50 };//{ 60, 55, 40,40,42,	40,	50 };			//{30,	80,	79.2,	70.55,	80.9,	57,	88.9};单位吨{ 80,	90,	91.5,	81.95,	75.3,	80,	85.18 };
	double A_rollCrn[NoStand]= { 0,	0,	0,	0,	0,	0,	0 };  //现场辊形{-450,	-426.125,	-294.4,	-177.875,	-200,	-150,	-200}; 

	//double A_rollCrn[NoStand]={70, 60, 50, 30, -40, -50, -60};  //现场综合辊形估计
	//double A_rollCrn[NoStand]={0, 0, 0, 0, -40, -50, -60};  //初始辊形
	double A_CrnTherm[NoStand]={0};//{26.475,	25.375,	24.375,	23.875,	18.125,	23.75,	18.075};	//热辊形
	//int A_flgBFiter[NoStand]={2, 2, 2, 2, 2, 2, 2};
	//int A_flgBFiter[NoStand]={0, 0, 0, 0, 1, 1, 1};
	//double kCrnSet[NoStand+1]={0.5, 0.5, 0.75, 0.87, 0.95, 1, 1, 1};
	//double kCrnSet[NoStand+1]={0.5, 0.75, 1, 1, 1, 1, 1, 1};
	//double kAdj[NoStand]={0.9, 0.93, 0.96, 1, 1.04, 1.07, 1.1};
	double kCrnSet[NoStand+1]={0.2, 0.6, 0.8, 0.9, 0.95, 1, 1, 1};

	//for (int i=0;i<NoStand;i++)
	//{
	//	A_C2in[i]=kCrnSet[i]*A_thickInMid[i]/A_thickOutMid[NoStand-1]*A_C2out[NoStand-1];
	//	A_C4in[i]=kCrnSet[i]*A_thickInMid[i]/A_thickOutMid[NoStand-1]*A_C4out[NoStand-1];
	//	A_EDin[i]=kCrnSet[i]*pow(A_thickInMid[i]/A_thickOutMid[NoStand-1],0.5)*A_EDout[NoStand-1];
	//	A_C2out[i]=kCrnSet[i+1]*A_thickOutMid[i]/A_thickOutMid[NoStand-1]*A_C2out[NoStand-1];
	//	A_C4out[i]=kCrnSet[i+1]*A_thickOutMid[i]/A_thickOutMid[NoStand-1]*A_C4out[NoStand-1];
	//	A_EDout[i]=kCrnSet[i+1]*pow(A_thickOutMid[i]/A_thickOutMid[NoStand-1],0.5)*A_EDout[NoStand-1];
	//}

	iFlagKs =3;	//11+standNo;	//A_iFlagKs[standNo]+1;		//采用不均匀的变形抗力
	//youngsModulus=A_youngsModulus[standNo]*1e11;		//		pa
	dTemp = 100;// A_dTemp[standNo] * 1.0;
	rollSpeed=A_rollSpeed[standNo];	//轧辊速度	m/s
	wrRadius=A_wrRadius[standNo];	//轧辊半径	m		
	brRadius=A_brRadius[standNo];	//轧辊半径	m
	stripWidth=A_stripWidth[standNo]*1.0;	//带宽 m
	dW=A_dW[standNo]*1e-3;		//半宽展
	rollingForce = (A_rollingForce[standNo]-2*A_bendingForce[standNo])*1e4; //总轧制力 N		//*kAssignAdj[NoStand-1-standNo]
	thickInMid = A_thickInMid[standNo]*1e-3;
	thickOutMid = A_thickOutMid[standNo]*1e-3;
	tensionInAvg = A_tensionInAvg[standNo]*1e6;	//入口张力均值 Pa
	tensionOutAvg = A_tensionOutAvg[standNo]*1e6;	//出口张力均值 Pa
	C2in = A_C2in[standNo]*1e-6;		//入口二次凸度 m
	C4in = A_C4in[standNo]*1e-6;
	EDin =A_EDin[standNo]*1e-6;
	C2out = A_C2out[standNo]*1e-6;
	C4out = A_C4out[standNo]*1e-6;
	EDout = A_EDout[standNo]*1e-6;
	egdeLen=A_egdeLen[standNo]*1e-3;	 //m	边降范围
	f2In = A_f2In[standNo];		//入口平坦度 IU
	f4In = A_f4In[standNo];
	shiftPos=A_shiftPos[standNo]*1e-3;
	deviation = A_deviation[standNo] * 1e-3;
	bendingForce=A_bendingForce[standNo]*1e4;
	rollCrn=A_rollCrn[standNo]*1e-6;
	CrnTherm=A_CrnTherm[standNo]*1e-6;

}

int CStripModel::Setup()
{
	char cBuffer[80]; 
	int iChoice=0;

	//cout << endl;
	//cout << "Your choice. Stand " <<standNo+1<<endl;
	//cout << "(0) Calculate " << endl;
	//cout << "(1) Set hIn="<<thickInMid*1e3<< endl; 
	//cout << "(2) Set hOut="<<thickOutMid*1e3<< endl; 
	//cout << "(3) Set StripWidth="<<int(stripWidth*1e3)<< endl; 
	//cout << "(4) Set RollingForce="<<int(rollingForce*1e-4)<< endl; 
	//cout << "(5) Set BendingForce="<<int(bendingForce*1e-4)<< endl; 
	//cout << "(6) Set C2In="<<int(C2in*1e6)<< endl; 
	//cout << "(7) Set C4In="<<int(C4in*1e6)<< endl; 
	//cout << "(8) Set EDIn="<<int(EDin*1e6)<< endl; 
	//cout << "(9) Set iFlagKs="<<iFlagKs<< endl; 
	//cout << "(10) Set ChambLen="<<int(ChambLen*1e3)<< endl; 
	//cout << "(99) QUIT" << endl;
	//cout << endl;
	//cout << "Input: "<<endl;// << flush;

	calculate();
	return -1;

	fgets(cBuffer, sizeof cBuffer, stdin);
	iChoice = atoi(cBuffer);
	cout <<endl;

	switch (iChoice) 
	{
	case 0:
		{
			calculate();
			break;
		}
	case 1:
		{
			cout << endl << "INPUT  hIn : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			thickInMid = atof(cBuffer)*1e-3;
			break;
		}
	case 2:
		{
			cout << endl << "INPUT  hOut : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			thickOutMid = atof(cBuffer)*1e-3;
			break;
		}
	case 3:
		{
			cout <<"INPUT  StripWidth : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			stripWidth=atof(cBuffer)*1e-3;
			break;   		
		}
	case 4:
		{
			cout << endl << "INPUT  RollingForce : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			rollingForce = atof(cBuffer)*1e4;
			break;
		}
	case 5:
		{
			cout << endl << "INPUT  BendingForce : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			bendingForce = atof(cBuffer)*1e4;
			break;
		}
	case 6:
		{
			cout << endl << "INPUT  Crown2 : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			C2in = atof(cBuffer)*1e-6;
			break;
		}
	case 7:
		{
			cout << endl << "INPUT  Crown4 : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			C4in = atof(cBuffer)*1e-6;
			break;
		}
	case 8:
		{
			cout << endl << "INPUT  edgeDrop : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			EDin = atof(cBuffer)*1e-6;
			break;
		}
	case 9:
		{
			cout << endl << "INPUT  Temperature Drop Mode: "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			iFlagKs = atoi(cBuffer);
			break;
		}
	case 10:
		{
			cout <<"INPUT  ChambLen : "<<endl;
			fgets(cBuffer, sizeof cBuffer, stdin);
			ChambLen=atof(cBuffer)*1e-3;
			break;   		
		}
	case 99:
		{
			cout << endl << "TERMINATING." << endl;
			return -1;
		}
	}
	return 0;
}

void CStripModel::calculate()
{
	int i, j;
	kup_rY = max(thickOutMid / thickInMid - 0.25, 0.5);	//1;	//横向位移更新速度
	double kup_pressure = 1;	//1;	//轧制力更新速度
	double kup_StrsR2R = 1;	//1;	//辊间力更新速度
	kUp = 1;//dh更新速度
	double kup_v0;//1e-3;
	//if (standNo < 3)kup_rY = 0.5;else kup_rY = 0.8;
	//时间测试
	clock_t start,finish;
	double totaltime;
	start=clock();

	//初始化
	//Initial();
	nIterT=0;
	do
	{
		/*double totaltime;
		clock_t start, finish;
		start = clock();*/
		
		//划分网格
		mesh();
		if (nIterT==0)
			speedInAvg=estimateSpeedIn();
		tensionOutDistri();

		//速度和应变
		speed();
		strainRate();

		//应力
		pressureXB();

		//轧辊
		Roll();
		
		//横向平衡
		solveMatrix();
		
		//计算最大偏差
		drYmax = 0;
		dhmax= 0;
		dpressuremax = 0;
		dpressurelinemax = 0;
		dStrsR2RUpMax = 0;
		dStrsR2RDnMax = 0;
		dflagContactUpMax = 0;
		dflagContactDnMax = 0;
		for (j = 0; j < 2*NoPointsY-1; j++)
		{
			dhmax = max(dhmax, fabs(dh[j] - dhUpdate[j]));
			dpressurelinemax = max(dpressurelinemax, fabs(pressureLine[j] - pressureLineUpdate[j]));
			for (i = 0; i < NoPointsX; i++)
			{
				drYmax = max(drYmax, fabs(rY[i][j] - rYUpdate[i][j]));
				dpressuremax = max(dpressuremax, fabs(pressure[i][j] - pressureUpdate[i][j]));
			}	
		}
		
			
		for (i = 0; i < NB_ALL; i++)
		{
			dflagContactUpMax = max(dflagContactUpMax, abs(flagContactUp[i] - flagContactUp_Old[i]));
			dflagContactDnMax = max(dflagContactDnMax, abs(flagContactDn[i] - flagContactDn_Old[i]));
			dStrsR2RUpMax = max(dStrsR2RUpMax, fabs(StrsR2RUp[i] - StrsR2RUpUpdate[i]));
			dStrsR2RDnMax = max(dStrsR2RDnMax, fabs(StrsR2RDn[i] - StrsR2RDnUpdate[i]));
		}

		//计算总轧制力偏差
		if (nIterT==0) RF_Old=rollingForce;
		dRF_iter=fabs(RF_Cal-RF_Old);
		dRF_Set=RF_Cal-rollingForce;
		RF_Old=RF_Cal;

		nIterT++;
		if (FlgOutput)	output();

		//更新出口应变分布与平坦度
		tensionOutDistri();	//内部没有更新！！！
		flatness();


		//修正横向流动和入口速度
		if (FlgAlarm)
			cout<<"nIterT="<<nIterT<<"  dTin="<<1e-6*(tensionInAvgCal-tensionInAvg)<<"  drYmax="<<1e6*drYmax<<"  FLmax="<<1e-6*FLmax		//边部节点距边界越近，FLmax可能越大，而增加迭代步数、单元数不能减小FLmax
			<<"  dpressureMax="<< 1e-6*dpressuremax << "  dpressurelineMax=" << 1e-6*dpressurelinemax <<"   ddhmax=" << 1e3*dhmax << "   dStrsR2RUpMax=" << dStrsR2RUpMax << "   dStrsR2RDnMax=" << dStrsR2RDnMax <<"   dflagContactUpMax=" << dflagContactUpMax << "   dflagContactDnMax=" << dflagContactDnMax << "   dRF_Set="<<1e-4*dRF_Set<<endl;
		//停止条件，控制精度,注意单位
		if ((fabs(tensionInAvgCal-tensionInAvg)>0.5e6 || drYmax>1e-6 || dpressuremax > 1e5 || fabs(dRF_Set) > 1e4 || dpressurelinemax > 1e5 || dhmax>1e-3 || dStrsR2RUpMax > 1e-1 || dStrsR2RDnMax > 1e-1 || dflagContactUpMax == 1 || dflagContactDnMax == 1) /*&& nIterT<200*/)
		{
			//更新入口速度
			kup_v0=0.75*min(0.5e-3, linearInterp(rollSpeed, 10, 2, 0.5e-3, 0.3e-3));//0.5	0.75
			speedInAvg+=kup_v0*(tensionInAvgCal-tensionInAvg)*1e-6;
			//更新横向流动,轧制力，dh，辊间力
			for (j = 0; j < 2 * NoPointsY - 1; j++)
			{
				dh[j] = (1 - kUp)*dh[j] + kUp * dhUpdate[j];
				pressureLine[j] = (1 - kup_pressure)*pressureLine[j] + kup_pressure * pressureLineUpdate[j];
				for (i = 0; i < NoPointsX; i++)
				{
					rY[i][j] = (1 - kup_rY)*rY[i][j] + kup_rY * rYUpdate[i][j];
					pressure[i][j] = (1 - kup_pressure)*pressure[i][j] + kup_pressure * pressureUpdate[i][j];
				}
					
			}
			for (i = 0; i < NB_ALL; i++)
			{
				StrsR2RUp[i] = (1 - kup_StrsR2R)*StrsR2RUp[i] + kup_StrsR2R * StrsR2RUpUpdate[i];
				StrsR2RDn[i] = (1 - kup_StrsR2R)*StrsR2RDn[i] + kup_StrsR2R * StrsR2RDnUpdate[i];
			}
				
			////更新弯辊力
			//double kup_bf=0.15*min(1, linearInterp(nIterT, 0, 50, 0.1, 1))*1e3;
			//bendingForce_OLD=bendingForce;
			//if (flgBFiter==1)	
			//	bendingForce += kup_bf*dFlat2Out;
			//else if (flgBFiter==2)	
			//	bendingForce -= 20*kup_bf*dCrn2Out*1e6;
			//cout<<"BF_OLD="<<1e-4*bendingForce_OLD<<"   BF_NEW="<<1e-4*bendingForce<<endl;
			//更新屈服应力
			if (dRF_iter<20e4)
				strength -= 0.3*dRF_Set/stripWidth/lc;
		}
		else
			break;

		//finish = clock();		//时间测试
		//totaltime = (double)(finish - start) / CLOCKS_PER_SEC;
		//cout << "\n一次求解时间为" << totaltime << "秒！" << endl;

	}while(true);

	//时间测试
	finish=clock();
	totaltime=(double)(finish-start)/CLOCKS_PER_SEC;
	CalTime = totaltime;
	cout<<"\n程序总运行时间为"<<totaltime<<"秒！"<<endl;


	CalrollGap();

	GetCrown(&C2out,&C4out,&EDout,&Wdgeout);
	//计算屈曲
	Buckle();
	//cout << "工作辊倾角：" << seita0 << endl;
	//system("pause");
	output();
	outputTotal();
}

void CStripModel::output()
{
	char	 fileName[100];
	char	 filePath[150];
	//sprintf(fileName, "F%d_Wid%.0f_h%.2f_RF%.0f_BF%.0f_C2i%.1f_C4i%.1f_ChamL%.0f_TD%d", standNo, stripWidth*1e3, thickOutMid*1e3, rollingForce*1e-4, bendingForce*1e-4, C2in*1e6, C4in*1e6, ChambLen*1e3, iFlagKs);
	sprintf(fileName, "F%d", standNo);		//便于excel宏处理

	int i, j;
	FILE *fp_w;

	//三向应力
	sprintf(filePath, ".\\1.Result\\1.Pressure_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");
	//P
	fprintf(fp_w, "Pz%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e-6*pressure[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	for (i = 0; i < NoPointsX; i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j = 0; j < 2 * NoPointsY - 1; j++)
			fprintf(fp_w, "%.2f, ", 1e-6*pressureUpdate[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	//sX
	fprintf(fp_w, "sX%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e-6*sX[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	//sY
	fprintf(fp_w, "sY%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e-6*sY[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	//sXY
	fprintf(fp_w, "sXY%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e-6*sXY[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");

	fclose(fp_w);

	//摩擦力
	sprintf(filePath, ".\\1.Result\\Fric_%s.csv", fileName);
	fp_w = fopen(filePath, "w");
	//X
	fprintf(fp_w, "FricX, ");
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e-6*fricX[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	//Y
	fprintf(fp_w, "FricY, ");
for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e-6*fricY[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");

	fclose(fp_w);

	//横向应力
	sprintf(filePath, ".\\1.Result\\FL_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");
	fprintf(fp_w, "FL%d  \n", nIterT);
	for (i=0;i<NoPointsX;i++)
	{
		for (j=0;j< 2 * NoPointsY - 1;j++)
		{
			fprintf(fp_w, "%.2f, ", 1e-6*totalForceLateral[i][j]);
		}
		fprintf(fp_w, "\n");
	}
	fclose(fp_w);

	//横向位移
	sprintf(filePath, ".\\1.Result\\2.rY_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");

	fprintf(fp_w, "rY%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");
	for (i=0;i<NoPointsX;i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j=0;j< 2 * NoPointsY - 1;j++)
			fprintf(fp_w, "%.2f, ", 1e6*rY[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	for (i = 0; i < NoPointsX; i++)
	{
		fprintf(fp_w, "%.1f, ", 1e3*cX[i][0]);
		for (j = 0; j < 2 * NoPointsY - 1; j++)
			fprintf(fp_w, "%.2f, ", 1e6*rYUpdate[i][j]);
		fprintf(fp_w, "\n");
	}
	fprintf(fp_w, "\n");
	fclose(fp_w);

	//出口平坦度估计
	sprintf(filePath, ".\\1.Result\\3.Flatness_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");
	fprintf(fp_w, "Flt%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");

	fprintf(fp_w, " , ");
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.2f, ", flatOut[j]);
	fprintf(fp_w, "\n");
	fprintf(fp_w, "\n");
	fclose(fp_w);

	//profile
	sprintf(filePath, ".\\1.Result\\4.Profile_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");

	fprintf(fp_w, "n%d, ", nIterT);
	//for (j=0;j<NoPointsY;j++)
	//	fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	//fprintf(fp_w, "\n");

	//fprintf(fp_w, " , ");
	//for (j=0;j<NoPointsY;j++)
	//	fprintf(fp_w, "%.5f, ", 1e3*thickOut[j]);

	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");

	fprintf(fp_w, " , ");
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", dh[j]*1e3);
	fprintf(fp_w, "\n");
	fprintf(fp_w, "\n");

	fclose(fp_w);

	//LinePressure
	sprintf(filePath, ".\\1.Result\\5.LinePressure_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");
	fprintf(fp_w, "lp%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");

	fprintf(fp_w, " , ");
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.2f, ", pressureLine[j]*1e-6);
	fprintf(fp_w, "\n");
	fprintf(fp_w, "\n");
	fclose(fp_w);

	//TensionOut
	sprintf(filePath, ".\\1.Result\\6.TensionOut%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");
	fprintf(fp_w, "To%d, ", nIterT);
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.1f, ", 1e3*cY[0][j]);
	fprintf(fp_w, "\n");

	fprintf(fp_w, " , ");
	for (j=0;j< 2 * NoPointsY - 1;j++)
		fprintf(fp_w, "%.2f, ", tensionOut[j]*1e-6);
	fprintf(fp_w, "\n");
	fprintf(fp_w, "\n");
	fclose(fp_w);

	//R2R pressure
	sprintf(filePath, ".\\1.Result\\7.R2Rpres_%s.csv", fileName);
	if (nIterT==1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");

	fprintf(fp_w, "n%d, ", nIterT);
	for (j=0;j<m_NB;j++)
		fprintf(fp_w, "%.1f, ", x_Roll[j]);
	fprintf(fp_w, "\n");


	fprintf(fp_w, " , ", nIterT);
	for (j=0;j<m_NB;j++)
		fprintf(fp_w, "%.3f, ", StrsR2RUp[j]*flagContactUp[j]);
	fprintf(fp_w, "\n");
	/*fprintf(fp_w, "\n");
	fclose(fp_w);*/

	fprintf(fp_w, " , ", nIterT);
	for (j = 0; j < m_NB; j++)
		fprintf(fp_w, "%.3f, ", StrsR2RDn[j] * flagContactDn[j]);
	fprintf(fp_w, "\n");
	fprintf(fp_w, "\n");
	fclose(fp_w);

	//Roll flat带钢坐标
	sprintf(filePath, ".\\1.Result\\8.RollFlat_%s.csv", fileName);
	if (nIterT == 1)
		fp_w = fopen(filePath, "w");
	else
		fp_w = fopen(filePath, "a");

	fprintf(fp_w, "n%d, ", nIterT);
	for (j = 0; j < 2 * NoPointsY - 1; j++)
			fprintf(fp_w, "%.1f, ", 1e3*cY[NoPointsX - 1][j]);
	fprintf(fp_w, "\n");


	fprintf(fp_w, " , ", nIterT);
	for (j = 0; j < 2 * NoPointsY - 1; j++)
		fprintf(fp_w, "%.3f, ", Yw_p_Flat[j]);
	fprintf(fp_w, "\n");
	fprintf(fp_w, "\n");
	fclose(fp_w);

	////横向位移
	//if (nIterT==1)
	//	fp_w = fopen(".\\1.Result\\rYnew.csv", "w");
	//else
	//	fp_w = fopen(".\\1.Result\\rYnew.csv", "a");
	//fprintf(fp_w, "rY%d  \n", nIterT);
	//for (i=0;i<NoPointsX;i++)
	//{
	//	for (j=0;j<NoPointsY;j++)
	//	{
	//		fprintf(fp_w, "%.2f, ", 1e6*rYupdate[i][j]);
	//	}
	//	fprintf(fp_w, "\n");
	//}
	//fclose(fp_w);

	 

	////轧制力矩阵结果
	//if (nIterT==1)
	//	fp_w = fopen(".\\1.Result\\PressureNew.csv", "w");
	//else
	//	fp_w = fopen(".\\1.Result\\PressureNew.csv", "a");
	//fprintf(fp_w, "Pz%d  \n", nIterT);
	//for (i=0;i<NoPointsX;i++)
	//{
	//	for (j=0;j<NoPointsY;j++)
	//		fprintf(fp_w, "%.2f, ", 1e-6*pressureUpdate[i][j]);
	//	fprintf(fp_w, "\n");
	//}
	//fclose(fp_w);
}

void CStripModel::outputTotal()
{
	//记录结果
	char	 filePath[100];
	sprintf(filePath, ".\\1.Result\\0.Results.csv");
	FILE	*fp1;
	if ( (fp1 = fopen(filePath, "r")) == NULL )
	{
		if ( (fp1 = fopen(filePath, "w")) != NULL )
		{ 
			fprintf(fp1, "Width, hIn, hOut, ChaLen, WrCrn, RF, yield, BF, C2in, C4in, EDin, f2in, f4in, TempD, nIter, " );
			fprintf(fp1, "C2out, C4out, EDout, Wdgeout, flt2, flt4, ");
			fprintf(fp1, "t_C2o, t_C4o, t_EDo, ");
			fprintf(fp1, "上辊系接触长度(mm), 下辊系接触长度(mm), 上辊系接触分段, 下辊系接触分段, 上辊系接触率, 下辊系接触率, ");
			fprintf(fp1, "Cwave, dE, dS, E_L, S_L, flat, len, height, wave, CalTime ");
			fprintf(fp1, "\n");
			fclose(fp1);
		}
	}
	else	fclose(fp1);

	if ( (fp1 = fopen(filePath, "a+")) == NULL )
	{
		cout<<"存储结果出错！"<<endl;
	}
	else
	{
		fprintf(fp1, "%4.0f, ", stripWidth*1e3);
		fprintf(fp1, "%4.1f, ", thickInMid*1e3);
		fprintf(fp1, "%4.1f, ", thickOutMid*1e3);
		fprintf(fp1, "%4.0f, ", ChambLen*1e3);
		fprintf(fp1, "%4.0f, ", rollCrn*1e6);
		fprintf(fp1, "%6.1f, ", rollingForce*1e-4);
		fprintf(fp1, "%6.2f, ", strength*1e-6);
		fprintf(fp1, "%6.1f, ", bendingForce*1e-4);
		fprintf(fp1, "%4.1f, ", C2in*1e6);
		fprintf(fp1, "%4.1f, ", C4in*1e6);
		fprintf(fp1, "%4.1f, ", EDin*1e6);
		fprintf(fp1, "%4.1f, ", f2In);
		fprintf(fp1, "%4.1f, ", f4In);
		fprintf(fp1, "%d, ", iFlagKs);
		fprintf(fp1, "%d, ", nIterT);

		fprintf(fp1, "%4.2f, ", C2out*1e6);
		fprintf(fp1, "%4.2f, ", C4out*1e6);
		fprintf(fp1, "%4.2f, ", EDout*1e6);
		fprintf(fp1, "%4.2f, ", Wdgeout*1e6);
		fprintf(fp1, "%4.1f, ", f2Out);
		fprintf(fp1, "%4.1f, ", f4Out);
		fprintf(fp1, "%4.2f, ", t_C2out*1e6);
		fprintf(fp1, "%4.2f, ", t_C4out*1e6);
		fprintf(fp1, "%4.2f, ", t_EDout*1e6);

		fprintf(fp1, "%6.1f, ", effectiveContactLength_Up);  // 上辊系接触长度(mm)
		fprintf(fp1, "%6.1f, ", effectiveContactLength_Dn);  // 下辊系接触长度(mm)
		fprintf(fp1, "%d, ", contactSegments_Up);            // 上辊系接触分段数
		fprintf(fp1, "%d, ", contactSegments_Dn);            // 下辊系接触分段数
		fprintf(fp1, "%.4f, ", contactRatio_Up);             // 上辊系接触率
		fprintf(fp1, "%.4f, ", contactRatio_Dn);             // 下辊系接触率

		fprintf(fp1, "%d, ", Cwave);
		fprintf(fp1, "%6.2f, ", b_dEmax);
		fprintf(fp1, "%6.2f, ", b_dSmax*1e-6);
		fprintf(fp1, "%6.2f, ", b_strainLimit);
		fprintf(fp1, "%6.2f, ", b_stressLimit*1e-6);
		fprintf(fp1, "%6.2f, ", b_dStain);
		fprintf(fp1, "%6.2f, ", b_waveLenth*1e3);
		fprintf(fp1, "%4.2f, ", b_waveHeight*1e3);
		fprintf(fp1, "%4.2f, ", b_waveness);
		fprintf(fp1, "%4.4f, ", CalTime);

		fprintf(fp1,"\n");
		fclose(fp1);
	}	
}