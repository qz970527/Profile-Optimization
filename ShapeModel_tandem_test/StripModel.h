//定义轧件变形计算的类，主要变量和函数
#pragma once

#include <cmath>
#include <vector>
#include <iostream>
#include <assert.h>
#include "BasicFunc.h"
#include "Constants.h"
#include "BasicDefine.hpp"

using namespace std;

class CStripModel 
{
public:
	void calculate();
	//void Initial();
	void Initial(int stdNo);
	int Setup();
	void mesh();
	double estimateStress();
	double estimateNeutralAngle();
	void tensionOutDistri();
	double estimateSpeedIn();
	void speed();
	void strainRate();
	void pressureXB();
	void solveMatrix();
	void CalrollGap();
	void flatness();
	void Buckle();
	void output();
	void outputTotal();
	//辊系初始化函数
	int Roll();
	// 设置辊系的材料特性、尺寸参数.  (注:这些参数在换辊周期内可认为是不变的)
	int SetCstPara(cRollMat	*pMat_Br_up,cRollMat	*pMat_Wr_up,cRollDim	*pDim_Br_up,cRollDim	*pDim_Wr_up, cRollMat	*pMat_Br_dn, cRollMat	*pMat_Wr_dn, cRollDim	*pDim_Br_dn, cRollDim	*pDim_Wr_dn);

	// 设置工作辊及支撑辊的磨损、热胀辊形. (注: 磨损为负值、热膨胀为正值)
	int SetWTProf(int		Nwear_Br = 0, double*	WearBr_UP = NULL, double*	WearBr_DN = NULL,				// [mm] 支撑辊磨损点数目与磨损量(半径)
		int		Nwear_Wr = 0, double*	WearWr_UP = NULL, double*	WearWr_DN = NULL,				// [mm] 工作辊磨损点数目与磨损量(半径)
		int		Nexp_Br = 0, double*	ExpBr_UP = NULL, double*	ExpBr_DN = NULL,				// [mm] 支撑辊热胀点数目与热胀量(半径)
		int		Nexp_Wr = 0, double*	ExpWr_UP = NULL, double * ExpWr_DN = NULL				// [mm] 工作辊热胀点数目与热胀量(半径)
	);	

	int MapRollProfile();

	int GetCrown(double *Cg2, double *Cg4, double *ED, double *wdge);

	double Foppl(double q);				// 输入q单位kN/mm，返回压扁mm
	void linearFoppl();					// 输入q单位kN/mm，返回斜率和截距
	void CalcEffectiveContactLength();	// 计算工作辊与支撑辊的有效接触长度

	double InfFunCof_flex(double xi,double xj,double Kf,double Ks);
	double InfFunCof_flat(double xi, double xj, double dxj,double ld);

	//辊系影响系数矩阵
	void A_flex_B_q_r();	//辊间力对支撑辊轧辊挠曲矩阵（辊系用）
	void A_flex_W_q_r();	//辊间力对工作辊轧辊挠曲矩阵（辊系用）
	void A_flex_q_s();		//辊间力对轧辊挠曲矩阵（轧件用）
	void A_flex_p_r();		//轧制力对轧辊挠曲矩阵（辊系用）
	void A_flex_p_s();		//轧制力对轧辊挠曲矩阵（轧件用）
	void A_flat_p();		//轧制力对轧辊压扁矩阵

	double rollSpeed;	//轧辊速度	m/s
	double wrRadius;	//轧辊半径	m
	double brRadius;	//轧辊半径	m
	double rollRadiusDF;	//压扁轧辊半径	m
	double lc;	//接触弧长	m

	double stripWidth;	//带宽 m
	double dW;	//出口宽展量 m
	double thickInMid;	//带钢厚度 m
	double thickOutMid;	//带钢厚度 m
	double thickInAvg;	//带钢厚度 m
	double thickOutAvg;	//带钢厚度 m
	double R_wr[2 * NoPointsY - 1];	//轧辊半径(考虑辊形)	m
	double thick[NoPointsX][2 * NoPointsY - 1];	//带钢厚度 m
	double thickIn[2 * NoPointsY - 1];	//带钢厚度 m
	double thickOut[2 * NoPointsY - 1];	//带钢厚度 m
	double rollingForce; //总轧制力 N
	double RF_Old; //总轧制力更新前 N
	double RF_Cal; //总轧制力计算值 N
	double dRF_iter; //总轧制力迭代差值 N
	double dRF_Set; //总轧制力与设定值之间的差值 N
	double dthkDx[NoPointsX][2 * NoPointsY - 1];	//厚度对x坐标的导数
	double dthkDy[NoPointsX][2 * NoPointsY - 1];	//厚度对y坐标的导数
	double thickOut_Old[2 * NoPointsY - 1];	//带钢厚度_更新前 m

	double C2in;			//入口二次凸度 m
	double C4in;			//入口四次凸度 m
	double EDin;			//入口边降 m
	double C2out;		//出口二次凸度 m
	double C4out;		//出口四次凸度 m
	double EDout;		//出口边降 m
	double Wdgeout;		//出口楔形 m
	double egdeLen;	//边降范围 m
	double f2In;			//入口平坦度 IU
	double f4In;			//入口平坦度 IU
	double f2Out;		//出口平坦度 IU
	double f4Out;		//出口平坦度 IU

	double youngsModulus;
	double A_E[2 * NoPointsY - 1];
	double dTemp;		//横向温差	C
	double poissonNumber;
	double strength;	//变形抗力 pa
	double Ks0[NoPointsX][2 * NoPointsY - 1];	//剪切变形抗力 pa (未补偿切应力)
	double Ks[NoPointsX][2 * NoPointsY - 1];	//剪切变形抗力 pa
	//double Ks[NoPointsY];	//剪切变形抗力 pa
	double a_Ks[9];	//变形抗力分布系数，八次多项式分布，带钢中间系数为1
	int iFlagKs;			//分布模式
	double angleN; //中性角估计值
	double xNP[2 * NoPointsY - 1];   //中性点坐标
	int iXn[2 * NoPointsY - 1];	//指示中性点前的点的序号

	double tensionInAvg;	//设定入口张力均值 Pa
	double tensionInAvgCal;	//算得入口张力均值 Pa
	double tensionOutAvg;	//出口张力均值 Pa
	double tensionIn[2 * NoPointsY - 1];	//入口张力分布 Pa
	double tensionOut[2 * NoPointsY - 1];	//出口张力分布 Pa
	double tensionOut_Set[2 * NoPointsY - 1];	//出口张力分布设定值 Pa
	double flatIn[2 * NoPointsY - 1];	//入口平坦度 IU
	double flatOut[2 * NoPointsY - 1];	//出口平坦度 IU

	double rYset[2 * NoPointsY - 1];
	double a1_s[2 * NoPointsY - 1];	//流线系数
	double a2_s[2 * NoPointsY - 1];	//流线系数
	double a3_s[2 * NoPointsY - 1];	//流线系数
	double a4_s[2 * NoPointsY - 1];	//流线系数
	double a5_s[2 * NoPointsY - 1];	//流线系数
	double rY[NoPointsX][2 * NoPointsY - 1];	//横向位移 m
	double cX[NoPointsX][2 * NoPointsY - 1];	//纵向位置坐标 m
	double cY[NoPointsX][2 * NoPointsY - 1];	//横向位置坐标	m
	double dX[NoPointsX][2 * NoPointsY - 1];	//节点对应长度 m
	double dY[NoPointsX][2 * NoPointsY - 1];	//节点对应宽度 m
	double dY0[2 * NoPointsY - 1];   //流线对应宽度
	double dY1[2 * NoPointsY - 1];   //流线对应宽度	出口
	double drYDx[NoPointsX][2 * NoPointsY - 1];	//横向位移对于流线x坐标的导数
	double drYDy0[NoPointsX][2 * NoPointsY - 1];	//横向位移对于流线初始y坐标的导数
	double rYUpdate[NoPointsX][2 * NoPointsY - 1];	//横向位移更新 m

	double speedInAvg;	//平均入口速度 m/s
	double speedIn[2 * NoPointsY - 1];	//入口速度 m/s
	double speedOutAvg;	//平均出口速度 m/s
	double vX[NoPointsX][2 * NoPointsY - 1];	//纵向速度 m/s
	double vY[NoPointsX][2 * NoPointsY - 1];	//横向速度 m/s
	double dvXDx[NoPointsX][2 * NoPointsY - 1];	//纵向速度x方向导数
	double dvXDy[NoPointsX][2 * NoPointsY - 1];	//纵向速度y方向导数
	double dvYDx[NoPointsX][2 * NoPointsY - 1];	//横向速度x方向导数
	double dvYDy[NoPointsX][2 * NoPointsY - 1];	//横向速度y方向导数
	double vsX[NoPointsX][2 * NoPointsY - 1];	//纵向相对滑动速度 m/s
	double vsY[NoPointsX][2 * NoPointsY - 1];	//横向相对滑动速度 m/s
	double vs[NoPointsX][2 * NoPointsY - 1];	//相对滑动速度 m/s
	//double rsX[NoPointsX][NoPointsY];	//纵向相对滑动位移 m
	//double rsY[NoPointsX][NoPointsY];	//横向相对滑动位移 m
	//double rs[NoPointsX][NoPointsY];	//相对滑动位移 m
	//double rsMax;	//极限预位移
	double vsMax;

	double fricCoef;	//摩擦系数
	double cFricX[NoPointsX][2 * NoPointsY - 1];
	double cFricY[NoPointsX][2 * NoPointsY - 1];
	double fricX[NoPointsX][2 * NoPointsY - 1];
	double fricY[NoPointsX][2 * NoPointsY - 1];

	double erX[NoPointsX][2 * NoPointsY - 1];	//纵向应变速率 /s
	double erY[NoPointsX][2 * NoPointsY - 1];	//横向应变速率 /s
	double erZ[NoPointsX][2 * NoPointsY - 1];	//厚向应变速率 /s
	double cerXY[NoPointsX][2 * NoPointsY - 1];	//横向切应变速率 /s
	double eH[NoPointsX][2 * NoPointsY - 1];	//应变速度强度 /s

	double sX[NoPointsX][2 * NoPointsY - 1];	//纵向应力 pa
	double sY[NoPointsX][2 * NoPointsY - 1];	//横向应力 pa
	double sXY[NoPointsX][2 * NoPointsY - 1];	//横向切应力 pa
	double pressure[NoPointsX][2 * NoPointsY - 1];	//轧制压力 pa
	double kPres2sZ[NoPointsX][2 * NoPointsY - 1];	//轧制压力到厚向应力的转换系数
	double pressureUpdate[NoPointsX][2 * NoPointsY - 1];	//轧制压力更新 pa
	double pressureLine[2 * NoPointsY - 1];	//轧制力分布 N/m
	double pressureLineUpdate[2 * NoPointsY - 1];	//更新轧制力分布 N/m
	double totalForceLateral[NoPointsX][2 * NoPointsY - 1];	//离散点的总横向外力 pa
	double erYnew[NoPointsX][2 * NoPointsY - 1];	//横向应变速率 /s
	int nIterT;								//迭代次数
	double CalTime;							//计算时间
	double drYmax;	//m
	double FLmax;	//pa
	double dpressuremax;				//最大轧制压力偏差 pa
	double dpressurelinemax;				//最大轧制压力偏差 N/m
	double kUp;		//dh更新速度
	double kup_rY;

	double dcerXYhDx[NoPointsX][2 * NoPointsY - 1];	//中间变量
	double dcerXYhDy[NoPointsX][2 * NoPointsY - 1];	//中间变量
	double dsYhDy[NoPointsX][2 * NoPointsY - 1];	//中间变量
	double alph[NoPointsX][2 * NoPointsY - 1];	//中间变量
	double beta[NoPointsX][2 * NoPointsY - 1];	//中间变量

	double rho_fit;		//样条拟合的非线性系数		一般在[-8, 8]之间，值越大非线性越小
	int Np_fit;			//样条点数
	double a_fit[9];

	//辊系模型
	//新加：
	int		m_NB;							// [--] 支持辊分段数目(注：应该为2的倍数)
	int		m_NW;							// [--] 工作辊分段数目
	double StrsR2RUp[NB_ALL];					// [kN/mm] 辊间力
	double StrsR2RUpUpdate[NB_ALL];			// [kN/mm] 求解出的辊间力
	double dStrsR2RUpMax;						// [kN/mm] 最大辊间力偏差
	int flagContactUp[NB_ALL];				// [--] 接触标志位
	int flagContactUp_Old[NB_ALL];			// [--] 接触标志位
	int dflagContactUpMax;
	double StrsR2RDn[NB_ALL];					// [kN/mm] 辊间力
	double StrsR2RDnUpdate[NB_ALL];			// [kN/mm] 求解出的辊间力
	double dStrsR2RDnMax;						// [kN/mm] 最大辊间力偏差
	int flagContactDn[NB_ALL];				// [--] 接触标志位
	int flagContactDn_Old[NB_ALL];			// [--] 接触标志位
	int dflagContactDnMax;
	double aFlatUp[NB_ALL];					// [mm2/kN] 压扁系数
	double bFlatUp[NB_ALL];					// [mm] 压扁截距
	double aFlatDn[NB_ALL];					// [mm2/kN] 压扁系数
	double bFlatDn[NB_ALL];					// [mm] 压扁截距
	double dh[2 * NoPointsY - 1];					// [mm] 辊系断面分布（轧件坐标）
	double dhUpdate[2 * NoPointsY - 1];				// [mm] 辊系断面分布更新
	double dhmax;							// [mm] 最大辊系断面分布偏差
	double x_Roll[NB_ALL];					// [mm]	x 各分段中心坐标
	double dx_Roll[NB_ALL];					// [mm]	各分段距离

	ROLL_PROF	m_Contour_wr_up;				// 
	ROLL_PROF	m_Contour_br_up;				// 
	ROLL_PROF	m_Contour_wr_dn;				// 
	ROLL_PROF	m_Contour_br_dn;				// 

	double m_Ee;							// 等效参数，赫兹接触时使用
	double m_De;							// 等效参数，赫兹接触时使用
	double m_CB;							// 等效参数，赫兹接触时使用
	double m_CW;							// 等效参数，赫兹接触时使用

	double m_Prof_BrGrd_UP[NB_ALL + 1];		// [mm] 支持辊磨削辊形（支承辊全长范围）		上辊系上辊面
	double m_Prof_WrGrd_UP[NB_ALL + 1];		// [mm] 工作辊磨削辊形（工作辊全长范围）		上辊系上辊面
	double m_Prof_BrAll_UP[NB_ALL + 1];		// [mm] 支持辊综合辊形（支持辊全长范围，头尾皆有数据点）	m_NB个数据点
	double m_Prof_WrAll_UP[NB_ALL + 1];		// [mm] 工作辊综合辊形（工作辊全长范围，头尾皆有数据点）	m_NB个数据点

	double m_Prof_BrGrd_DN[NB_ALL + 1];		// [mm] 支持辊磨削辊形（支承辊全长范围）		下辊系下辊面
	double m_Prof_WrGrd_DN[NB_ALL + 1];		// [mm] 工作辊磨削辊形（工作辊全长范围）		下辊系下辊面
	double m_Prof_BrAll_DN[NB_ALL + 1];		// [mm] 支持辊综合辊形（支持辊全长范围，头尾皆有数据点）	m_NB个数据点
	double m_Prof_WrAll_DN[NB_ALL + 1];		// [mm] 工作辊综合辊形（工作辊全长范围，头尾皆有数据点）	m_NB个数据点
	//上辊系
	double Array_flex_q_b_up[NB_ALL][NB_ALL];
	double Array_flex_q_w_up[NB_ALL][NB_ALL];
	double Array_flex_q_s_up[2 * NoPointsY - 1][NB_ALL];
	
	//下辊系
	double Array_flex_q_b_dn[NB_ALL][NB_ALL];
	double Array_flex_q_w_dn[NB_ALL][NB_ALL];
	double Array_flex_q_s_dn[2 * NoPointsY - 1][NB_ALL];

	//轧制压力产生的挠曲和压扁
	double Array_flex_p_w[NB_ALL][2 * NoPointsY - 1];
	double Array_flex_p_s[2 * NoPointsY - 1][2 * NoPointsY - 1];
	double Array_flat_p[2 * NoPointsY - 1][2 * NoPointsY - 1];
	double Array_flat_p_0[2 * NoPointsY - 1];

	double m_Prof_Br_UP[NB_ALL];				// [mm] 支撑辊半径综 合辊形
	double m_Prof_Wr_R_UP[NB_ALL];				// [mm] 工作辊半径综合辊形
	double m_Prof_Br_DN[NB_ALL];				// [mm] 支撑辊半径综合辊形
	double m_Prof_Wr_R_DN[NB_ALL];				// [mm] 工作辊半径综合辊形
	double m_Prof_Wr_S_UP[2 * NoPointsY - 1];		// [mm] 工作辊半径综合辊形（耦合用）
	double m_Prof_Wr_S_DN[2 * NoPointsY - 1];		// [mm] 工作辊半径综合辊形（耦合用）
	double m_Prof_Wr_R_UP_0;						// [mm] 支撑辊中心位置工作辊半径综合辊形（耦合用）
	double m_Prof_Wr_R_DN_0;						// [mm] 支撑辊中心位置工作辊半径综合辊形（耦合用）
	double m_Gap[2 * NoPointsY - 1];			// [ m ]	全辊缝(带钢厚度不均匀分布情况)

	double Yb_Fd_UP[NB_ALL];					// [mm]	压下力支撑辊挠曲
	double Yw_Fb_W_UP[NB_ALL];					// [mm]	弯辊力工作辊挠曲（辊系用）
	double Yw_Fb_S_UP[2 * NoPointsY - 1];			// [mm]	弯辊力工作辊挠曲（轧件用）
	double Yb_Fd_DN[NB_ALL];					// [mm]	压下力支撑辊挠曲
	double Yw_Fb_W_DN[NB_ALL];					// [mm]	弯辊力工作辊挠曲（辊系用）
	double Yw_Fb_S_DN[2 * NoPointsY - 1];			// [mm]	弯辊力工作辊挠曲（轧件用）
	double Yw_p_S[2 * NoPointsY - 1];			// [mm]	轧制力工作辊挠曲（轧件用）
	double Yw_p_W[NB_ALL];					// [mm]	轧制力工作辊挠曲（辊系用）
	double Yw_p_Flat[2 * NoPointsY - 1];		// [mm]	轧制力工作辊压扁（轧件用）

	double m_flt_UP;							// [mm] 中心压变量
	double seita0_UP;							// [--]工作辊中心倾角
	double m_flt_DN;							// [mm] 中心压变量
	double seita0_DN;							// [--]工作辊中心倾角
	
	double	m_E_Br;							// [  GPa   ]	弹性模量
	double	m_E_Wr;							// [  GPa   ]	弹性模量
	double	m_Nu_Br;						// [ ------ ]	泊松比
	double	m_Nu_Wr;						// [ ------ ]	泊松比
	double	m_Kf_B, m_Kf_W;					// [  ] 抗弯刚度 flexural rigidity
	double	m_Ks_B, m_Ks_W;					// [  ] 剪切刚度 shear stiffness

	double	m_DiaBr;						//[mm] 支持辊直径
	double	m_DiaWr;						//[mm] 工作辊直径

	double	m_LenBr;						//[mm] 支持辊长度
	double	m_LenWr;						//[mm] 工作辊长度
	double	m_LFrcDwn;						//[mm] 压下力作用位置之间的距离
	double	m_LFrcBnd;						//[mm] 弯辊力作用位置之间的距离

	// 有效接触长度相关参数
	double effectiveContactLength_Up;		//[mm] 上辊系工作辊与支撑辊有效接触长度
	double effectiveContactLength_Dn;		//[mm] 下辊系工作辊与支撑辊有效接触长度
	int contactSegments_Up;					//[--] 上辊系接触分段数
	int contactSegments_Dn;					//[--] 下辊系接触分段数
	double contactRatio_Up;					//[--] 上辊系接触率(接触长度/支撑辊长度)
	double contactRatio_Dn;					//[--] 下辊系接触率(接触长度/支撑辊长度)


	double deviation;				//跑偏位置  m 注：与上工作辊正窜方向一直为正
	double shiftPos;				//窜辊位置  m
	double bendingForce;		//弯辊力（单侧）	N
	double bendingForce_OLD;		//上次计算采用的弯辊力（单侧）	N
	int flgBFiter;			//弯辊力迭代标志	0-不调整；1-平坦度；2-凸度
	double aimFlat2Out;		//出口二次浪形目标值		IU
	double aimCrn2Out;		//出口二次凸度目标值		m
	double dFlat2Out;		//出口二次浪形差值		IU
	double dCrn2Out;		//出口二次凸度差值		m
	double ChambLen;     //支持辊倒角长度 m
	double rollCrn;     //工作辊半径凸度 m
	double CrnTherm;     //工作辊半径热凸度 m

	//屈曲，小张力情况下
	double B0,B2, B4;  //平坦度分布拟合多项式系数 y=B0+ B2*x^2 +B4*x^4
	int		Cwave;								//浪形模式
	double  b_dEmax;							//最大应变量		IU
	double	b_dSmax;							//最大应力差	pa
	double	b_strainLimit;					//屈曲应力	pa
	double	b_stressLimit;					//屈曲应力	pa
	double	b_dStain;							//延伸率差	IU
	double	b_waveLenth;					//lw波长	m
	double	b_waveHeight;					//半波高	m
	double	b_waveness;						//波浪度		%

	//连轧用参数
	int standNo;									//机架号
	double t_profileIn[2 * NoPointsY - 1];			//入口断面厚度（考虑二次变形）	m
	double t_profileOut[2 * NoPointsY - 1];		//出口断面厚度（考虑二次变形）	m
	double t_flatnessIn[2 * NoPointsY - 1];			//入口平坦度	（考虑二次变形）IU
	double t_flatnessOut[2 * NoPointsY - 1];		//出口平坦度	（考虑二次变形）IU
	double t_C2out;			//二次凸度
	double t_C4out;			//二次凸度
	double t_EDout;			//二次凸度
};

