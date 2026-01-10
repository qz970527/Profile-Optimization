#include "stdafx.h"
#include <windows.h>
#include "StripModel.h"


#include<iostream>
#include<string>
#include<vector>
#include <sstream>
#include <fstream>

int CStripModel::Roll()
{
	int ret;

	double elapsedTime;
	if (nIterT == 0)
	{
		//初始化轧辊参数
		cRollMat *pMat_Br_up = new cRollMat;
		cRollMat *pMat_Wr_up = new cRollMat;
		cRollDim *pDim_Br_up = new cRollDim;
		cRollDim *pDim_Wr_up = new cRollDim;

		cRollMat *pMat_Br_dn = new cRollMat;
		cRollMat *pMat_Wr_dn = new cRollMat;
		cRollDim *pDim_Br_dn = new cRollDim;
		cRollDim *pDim_Wr_dn = new cRollDim;

		/*****************************************上辊系*****************************************/

		/////上辊系工作辊支撑辊都输入上表面（左边OS侧,右边DS？）
		//无限冷硬
		pMat_Wr_up->K = 30.0;
		pMat_Wr_up->Rho = 7850.0;
		pMat_Wr_up->Cp = 470.0;
		pMat_Wr_up->E = 180.0E9;	//2.1e11;//		统一轧辊弹性模量
		pMat_Wr_up->Nu = 0.3;
		pMat_Wr_up->Alpha = 11.5E-6;
		// 高铬铸铁轧辊
		pMat_Br_up->K = 30.0;
		pMat_Br_up->Rho = 7700.0;
		pMat_Br_up->Cp = 470.0;
		pMat_Br_up->E = 2.15e11;//	190.0E9;		//2.1e11;//		统一轧辊弹性模量
		pMat_Br_up->Nu = 0.3;
		pMat_Br_up->Alpha = 11.0E-6;

		pDim_Wr_up->DiaBody = wrRadius * 1e3 * 2;					// [mm] 辊身直径
		pDim_Wr_up->DiaNeck = 2 / 3 * pDim_Wr_up->DiaBody;				// [mm] 辊颈直径
		pDim_Wr_up->LenBody = 2250;					// [mm] 辊身长度
		pDim_Wr_up->LenNeck = 600;					// [mm] 辊颈长度(单侧)
		pDim_Wr_up->LenForce = 3300;					// [mm] 压下力(Br)/弯辊力(Wr)作用位置之间的距离
		pDim_Wr_up->Contour.Type = 0;
		pDim_Wr_up->Contour.Prof.Con.crown = rollCrn * 1e3;	//-0.07;		//m2mm	半径

		pDim_Br_up->DiaBody = brRadius * 1e3 * 2;	//1385;	//700*2;					// [mm] 辊身直径
		pDim_Br_up->DiaNeck = 2 / 3 * pDim_Br_up->DiaBody;					// [mm] 辊颈直径
		pDim_Br_up->LenBody = 2050;					// [mm] 辊身长度
		pDim_Br_up->LenNeck = 700;					// [mm] 辊颈长度(单侧)
		pDim_Br_up->LenForce = 3300;					// [mm] 压下力(Br)/弯辊力(Wr)作用位置之间的距离
		pDim_Br_up->Contour.Type = 0;
		pDim_Br_up->Contour.Prof.Con.crown = 0;			//mm	半径


		int flagwrup = 0;/////上辊系工作辊支撑辊都输入上表面
		if (standNo <3 )		//CVC辊形,F1-F3
		{
			pDim_Wr_up->Contour.Type = 3;
			pDim_Wr_up->Contour.Prof.VC.order = 3;                  
			pDim_Wr_up->Contour.A[0] = 0;           //2025.12月负凸度增加100      //2025.12月负凸度增加50     //2025.4月-12月现场辊形                   //魏老师时期F1-F3辊形参数
			pDim_Wr_up->Contour.A[1] = 1.575179E-03; //0.001823016;                            //0.001698885;              //1.575179E-03;                     //1.297172E-03;
			pDim_Wr_up->Contour.A[2] = -1.706916E-06; //-1.94889E-06;                          // -1.8279E-06;             // -1.706916E-06;                   //-1.537295E-06;
			pDim_Wr_up->Contour.A[3] = 5.037046E-10;  //5.69547E-10;                           //5.36626E-10;              //5.037046E-10;                    //4.806600E-10;
		}
		if (2 < standNo && standNo < 7)		//CVC辊形,F5-F7
		{
			pDim_Wr_up->Contour.Type = 3;
			pDim_Wr_up->Contour.Prof.VC.order = 3;
			pDim_Wr_up->Contour.A[0] = 0;                    //2025.4月F4-F7辊形输入           //魏老师设计时F4-F7辊形输入
			pDim_Wr_up->Contour.A[1] = 1.244715E-03;       // 1.244715E-03;                      //1.210005E-3;
			pDim_Wr_up->Contour.A[2] = -1.356750E-06;      //-1.356750E-06;                      //-1.34E-6;
			pDim_Wr_up->Contour.A[3] = 4.020001E-10;       // 4.020001E-10;                      //4.02E-10;
		}


		/*int flagwr = 0;
		if (standNo >= 4 && standNo < 7 && flagwr)
		{
			pDim_Wr_up->Contour.Type = 3;
			pDim_Wr_up->Contour.Prof.VC.order = 3;
			pDim_Wr_up->Contour.A[0] = 0;
			pDim_Wr_up->Contour.A[1] = 0.00108333;
			pDim_Wr_up->Contour.A[2] = -1.07266E-06;
			pDim_Wr_up->Contour.A[3] = 2.90487E-10;

		}*/


		if (pDim_Wr_up->Contour.Type == 0)
		{
			pDim_Wr_up->Contour.Prof.VC.order = 2;
			pDim_Wr_up->Contour.A[0] = 0;
			pDim_Wr_up->Contour.A[1] = 4 * pDim_Wr_up->Contour.Prof.Con.crown / pDim_Wr_up->LenBody;
			pDim_Wr_up->Contour.A[2] = -4 * pDim_Wr_up->Contour.Prof.Con.crown / T2(pDim_Wr_up->LenBody);
		}


		//VCR辊形

		int flagVCRF4F5F6F7 = 0;
		int flagVCRF1F2F3 = 1;////下辊也是这个参数
		if ( standNo < 3 && flagVCRF1F2F3)		    //f2
		{										//魏老师设计BCR辊形
												/*pDim_Br_up->Contour.Type = 3;
												pDim_Br_up->Contour.Prof.VCR.order = 6;
												pDim_Br_up->Contour.A[0] = 1.9012430E-01;
												pDim_Br_up->Contour.A[1] = 1.1479510E-02;
												pDim_Br_up->Contour.A[2] = -3.4030150E-05;
												pDim_Br_up->Contour.A[3] = 5.1388190E-08;
												pDim_Br_up->Contour.A[4] = -4.1172570E-11;
												pDim_Br_up->Contour.A[5] = 1.6726470E-14;
												pDim_Br_up->Contour.A[6] = -2.7197510E-18;*/
			/////姚老师设计上游F2机架支撑辊
			/*pDim_Br_up->Contour.Type = 3;
			pDim_Br_up->Contour.Prof.VCR.order = 8;
			pDim_Br_up->Contour.A[0] = 0;
			pDim_Br_up->Contour.A[1] = 3.1726349E-03;
			pDim_Br_up->Contour.A[2] = -1.4458646E-05;
			pDim_Br_up->Contour.A[3] = 3.3658342E-08;
			pDim_Br_up->Contour.A[4] = -4.5286245E-11;
			pDim_Br_up->Contour.A[5] = 3.7583992E-14;
			pDim_Br_up->Contour.A[6] = -1.9063076E-17;
			pDim_Br_up->Contour.A[7] = 5.4154110E-21;
			pDim_Br_up->Contour.A[8] = -6.6041598E-25;*/

			/*pDim_Br_up->Contour.Type = 3;
			pDim_Br_up->Contour.Prof.VCR.order = 8;
			pDim_Br_up->Contour.A[0] = 0;
			pDim_Br_up->Contour.A[1] = 2.8328924E-03;
			pDim_Br_up->Contour.A[2] = -1.3209435E-05;
			pDim_Br_up->Contour.A[3] = 3.0561162E-08;
			pDim_Br_up->Contour.A[4] = -4.0465267E-11;
			pDim_Br_up->Contour.A[5] = 3.3091673E-14;
			pDim_Br_up->Contour.A[6] = -1.6620509E-17;
			pDim_Br_up->Contour.A[7] = 4.6995465E-21;
			pDim_Br_up->Contour.A[8] = -5.7311543E-25;*/
			
			//姚老师设计上游机架支撑辊匹配100μm工作辊
			pDim_Br_up->Contour.Type = 3;
			pDim_Br_up->Contour.Prof.VCR.order = 6;
			pDim_Br_up->Contour.A[0] = 0;
			pDim_Br_up->Contour.A[1] = 2.008556E-03;
			pDim_Br_up->Contour.A[2] = -8.023355E-06;
			pDim_Br_up->Contour.A[3] = 1.369985E-08;
			pDim_Br_up->Contour.A[4] = -1.130619E-11;
			pDim_Br_up->Contour.A[5] = 4.595404E-15;
			pDim_Br_up->Contour.A[6] = -7.472201E-19;

			//姚老师设计上游机架支撑辊匹配50μm工作辊
			/*pDim_Br_up->Contour.Type = 3;
			pDim_Br_up->Contour.Prof.VCR.order = 8;
			pDim_Br_up->Contour.A[0] = 0;
			pDim_Br_up->Contour.A[1] = 2.9035371E-03;
			pDim_Br_up->Contour.A[2] = -1.3287212E-05;
			pDim_Br_up->Contour.A[3] = 3.0584207E-08;
			pDim_Br_up->Contour.A[4] = -4.0465267E-11;
			pDim_Br_up->Contour.A[5] = 3.3091673E-14;
			pDim_Br_up->Contour.A[6] = -1.6620509E-17;
			pDim_Br_up->Contour.A[7] = 4.6995465E-21;
			pDim_Br_up->Contour.A[8] = -5.7311543E-25;*/
		}
		else if (standNo > 2 && standNo < 7 && flagVCRF4F5F6F7)		//f5-f7
		{
			pDim_Br_up->Contour.Type = 1;
			pDim_Br_up->Contour.Prof.VCR.order = 8;
			pDim_Br_up->Contour.A[0] = 0;
			pDim_Br_up->Contour.A[1] = 2.6367787E-03;
			pDim_Br_up->Contour.A[2] = -1.1807425E-05;
			pDim_Br_up->Contour.A[3] = 2.6919741E-08;
			pDim_Br_up->Contour.A[4] = -3.5552551E-11;
			pDim_Br_up->Contour.A[5] = 2.9074153E-14;
			pDim_Br_up->Contour.A[6] = -1.4602683E-17;
			pDim_Br_up->Contour.A[7] = 4.1289945E-21;
			pDim_Br_up->Contour.A[8] = -5.0353592E-25;
		}
		//else if (standNo > 7 && flagVCRup)		//f7
		//{
		//	pDim_Br_up->Contour.Type = 1;
		//	pDim_Br_up->Contour.Prof.VCR.order = 6;
		//	pDim_Br_up->Contour.A[0] = 0;
		//	pDim_Br_up->Contour.A[1] = 3.1684754560E-03;
		//	pDim_Br_up->Contour.A[2] = -1.0405945640E-05;
		//	pDim_Br_up->Contour.A[3] = 1.8285482490E-08;
		//	pDim_Br_up->Contour.A[4] = -1.7893879150E-11;
		//	pDim_Br_up->Contour.A[5] = 9.1954435870E-15;
		//	pDim_Br_up->Contour.A[6] = -1.9399670010E-18;
		//}

		if (pDim_Br_up->Contour.Type == 0)
		{
			pDim_Br_up->Contour.Prof.VCR.order = 2;
			pDim_Br_up->Contour.A[0] = 0;
			pDim_Br_up->Contour.A[1] = 4 * pDim_Br_up->Contour.Prof.Con.crown / pDim_Br_up->LenBody;
			pDim_Br_up->Contour.A[2] = -4 * pDim_Br_up->Contour.Prof.Con.crown / T2(pDim_Br_up->LenBody);
		}

		/*****************************************下辊系*****************************************/

		/////下辊系工作辊支撑辊都输入下表面
		//无限冷硬
		pMat_Wr_dn->K = 30.0;
		pMat_Wr_dn->Rho = 7850.0;
		pMat_Wr_dn->Cp = 470.0;
		pMat_Wr_dn->E = 180.0E9;	//2.1e11;//		统一轧辊弹性模量
		pMat_Wr_dn->Nu = 0.3;
		pMat_Wr_dn->Alpha = 11.5E-6;
		// 高铬铸铁轧辊
		pMat_Br_dn->K = 30.0;
		pMat_Br_dn->Rho = 7700.0;
		pMat_Br_dn->Cp = 470.0;
		pMat_Br_dn->E = 2.15e11;//	190.0E9;		//2.1e11;//		统一轧辊弹性模量
		pMat_Br_dn->Nu = 0.3;
		pMat_Br_dn->Alpha = 11.0E-6;

		pDim_Wr_dn->DiaBody = wrRadius * 1e3 * 2;					// [mm] 辊身直径
		pDim_Wr_dn->DiaNeck = 2 / 3 * pDim_Wr_dn->DiaBody;				// [mm] 辊颈直径
		pDim_Wr_dn->LenBody = 2250;					// [mm] 辊身长度
		pDim_Wr_dn->LenNeck = 600;					// [mm] 辊颈长度(单侧)
		pDim_Wr_dn->LenForce = 3300;					// [mm] 压下力(Br)/弯辊力(Wr)作用位置之间的距离
		pDim_Wr_dn->Contour.Type = 0;
		pDim_Wr_dn->Contour.Prof.Con.crown = -rollCrn * 1e3;	//-0.07;		//m2mm	半径

		pDim_Br_dn->DiaBody = brRadius * 1e3 * 2;	//1385;	//700*2;					// [mm] 辊身直径
		pDim_Br_dn->DiaNeck = 2 / 3 * pDim_Br_dn->DiaBody;					// [mm] 辊颈直径
		pDim_Br_dn->LenBody = 2050;					// [mm] 辊身长度
		pDim_Br_dn->LenNeck = 700;					// [mm] 辊颈长度(单侧)
		pDim_Br_dn->LenForce = 3300;					// [mm] 压下力(Br)/弯辊力(Wr)作用位置之间的距离
		pDim_Br_dn->Contour.Type = 0;
		pDim_Br_dn->Contour.Prof.Con.crown = 0;			//mm	半径

		int flagwrdo = 0;

		if ( standNo <3 )		//CVC辊形,F1-F3
		{
			pDim_Wr_dn->Contour.Type = 3;
			pDim_Wr_dn->Contour.Prof.VC.order = 3;
			pDim_Wr_dn->Contour.A[0] = 0;          // 2025.12月负凸度增加100     // 2025.12月负凸度增加50                 // 2025.4.1-12月现场正常辊形输入系数     // 2025.4.1现场异常辊形输入系数（和上辊系数一样一样）       //仿真魏老师正常辊形系数         //仿真魏老师时的错误下工作辊辊形，其实上错了的话下工作辊下表面和上工作辊上表面是一个曲线，曲线系数也相同  
			pDim_Wr_dn->Contour.A[1] = 1.544069E-03;   // 0.001703016;              //0.00162333;                         //1.544069E-03;                        //1.575179E-03;                                             //1.6793683E-3;                      //1.297172E-03;
			pDim_Wr_dn->Contour.A[2] = -1.693090E-06;  //-1.89556E-06 ;             //-1.79432E-06;                        //-1.693090E-06;                        //-1.706916E-06;                                            //-1.70716E-6;                       //-1.537295E-06; 
			pDim_Wr_dn->Contour.A[3] = 5.037046E-10;   //5.69547E-10;               //5.36626E-10;                          // 5.037046E-10;                          // 5.037046E-10;                                           //4.8066E-10;                         // 4.806600E-10;
		} 
		if (2 <standNo && standNo < 7 )		//CVC辊形,F4-F7
		{
			pDim_Wr_dn->Contour.Type = 3;
			pDim_Wr_dn->Contour.Prof.VC.order = 3;
			pDim_Wr_dn->Contour.A[0] = 0;                //2025.4月错误辊形（一样的）    //2025.4月正常辊形                       //仿真魏老师错误辊形系数      //仿真魏老师正常辊形系数 
			pDim_Wr_dn->Contour.A[1] = 1.244715E-03;     //  1.244715E-03;               //  -1.244715E-03;                      //1.210005E-3;               //1.285375E-03;
			pDim_Wr_dn->Contour.A[2] = -1.356750E-06;    //   -1.356750E-06;             // 1.356750E-06;                         //-1.34E-6;                  //-1.373500E-06;
			pDim_Wr_dn->Contour.A[3] = 4.020001E-10;     //  4.020001E-10;               // -4.020001E-10;                       //4.02E-10;                   //4.020000E-10;
		}
		if (pDim_Wr_dn->Contour.Type == 0)
		{
			pDim_Wr_dn->Contour.Prof.VC.order = 2;
			pDim_Wr_dn->Contour.A[0] = 0;
			pDim_Wr_dn->Contour.A[1] = 4 * pDim_Wr_dn->Contour.Prof.Con.crown / pDim_Wr_dn->LenBody;
			pDim_Wr_dn->Contour.A[2] = -4 * pDim_Wr_dn->Contour.Prof.Con.crown / T2(pDim_Wr_dn->LenBody);
		}

		//VCR辊形

		int flagVCRdown = 0;
		if ( standNo < 3 && flagVCRF1F2F3)		//f1-f4
		{                                                           //魏老师设计F2支撑辊下辊系辊形
																	/*	pDim_Br_dn->Contour.Type = 1;
																		pDim_Br_dn->Contour.Prof.VCR.order = 6;
																		pDim_Br_dn->Contour.A[0] = 1.8556230E+00;
																		pDim_Br_dn->Contour.A[1] = -1.2776030E-02;
																		pDim_Br_dn->Contour.A[2] = 3.5656060E-05;
																		pDim_Br_dn->Contour.A[3] = -5.1916960E-08;
																		pDim_Br_dn->Contour.A[4] = 4.1172580E-11;
																		pDim_Br_dn->Contour.A[5] = -1.6726470E-14;
																		pDim_Br_dn->Contour.A[6] = 2.7197510E-18;*/



			/////姚老师设计上游机架支撑辊下辊系辊形
			/*pDim_Br_dn->Contour.Type = 3;
			pDim_Br_dn->Contour.Prof.VCR.order = 8;
			pDim_Br_dn->Contour.A[0] = 0;
			pDim_Br_dn->Contour.A[1] = -4.9012633E-03;
			pDim_Br_dn->Contour.A[2] = 1.6627094E-05;
			pDim_Br_dn->Contour.A[3] = -3.4363529E-08;
			pDim_Br_dn->Contour.A[4] = 4.5286245E-11;
			pDim_Br_dn->Contour.A[5] = -3.7583992E-14;
			pDim_Br_dn->Contour.A[6] = 1.9063076E-17;
			pDim_Br_dn->Contour.A[7] = -5.4154110E-21;
			pDim_Br_dn->Contour.A[8] = 6.6041598E-25;*/
			//姚老师设计上游机架支撑辊匹配100μm工作辊
		/*	pDim_Br_dn->Contour.Type = 3;
			pDim_Br_dn->Contour.Prof.VCR.order = 8;
			pDim_Br_dn->Contour.A[0] = 0;
			pDim_Br_dn->Contour.A[1] = -4.7868130E-03;
			pDim_Br_dn->Contour.A[2] = 1.5661336E-05;
			pDim_Br_dn->Contour.A[3] = -3.1358528E-08;
			pDim_Br_dn->Contour.A[4] = 4.0465267E-11;
			pDim_Br_dn->Contour.A[5] = -3.3091673E-14;
			pDim_Br_dn->Contour.A[6] = 1.6620509E-17;
			pDim_Br_dn->Contour.A[7] = -4.6995465E-21;
			pDim_Br_dn->Contour.A[8] = 5.7311543E-25;*/

			//姚老师设计上游机架支撑辊匹配100μm工作辊
			pDim_Br_dn->Contour.Type = 3;
			pDim_Br_dn->Contour.Prof.VCR.order = 6;
			pDim_Br_dn->Contour.A[0] = 0;
			pDim_Br_dn->Contour.A[1] = -4.304861E-03;
			pDim_Br_dn->Contour.A[2] = 1.090490E-05;
			pDim_Br_dn->Contour.A[3] = -1.463693E-08;
			pDim_Br_dn->Contour.A[4] = 1.130619E-11;
			pDim_Br_dn->Contour.A[5] = -4.595404E-15;
			pDim_Br_dn->Contour.A[6] = 7.472201E-19;

			//姚老师设计上游机架支撑辊匹配50μm工作辊
		/*	pDim_Br_dn->Contour.Type = 3;
			pDim_Br_dn->Contour.Prof.VCR.order = 8;
			pDim_Br_dn->Contour.A[0] = 0;
			pDim_Br_dn->Contour.A[1] = -4.7445137E-03;
			pDim_Br_dn->Contour.A[2] = 1.5597385E-05;
			pDim_Br_dn->Contour.A[3] = -3.1335482E-08;
			pDim_Br_dn->Contour.A[4] = 4.0465267E-11;
			pDim_Br_dn->Contour.A[5] = -3.3091673E-14;
			pDim_Br_dn->Contour.A[6] = 1.6620509E-17;
			pDim_Br_dn->Contour.A[7] = -4.6995465E-21;
			pDim_Br_dn->Contour.A[8] = 5.7311543E-25;*/
		}
		else if (standNo > 2 && flagVCRF4F5F6F7)		//f4-f7
		{
			pDim_Br_dn->Contour.Type = 1;
			pDim_Br_dn->Contour.Prof.VCR.order = 8;
			pDim_Br_dn->Contour.A[0] = 0;
			pDim_Br_dn->Contour.A[1] = -4.0163746E-03;
			pDim_Br_dn->Contour.A[2] = 1.3538036E-05;
			pDim_Br_dn->Contour.A[3] = -2.7482542E-08;
			pDim_Br_dn->Contour.A[4] = 3.5552551E-11;
			pDim_Br_dn->Contour.A[5] = -2.9074153E-14;
			pDim_Br_dn->Contour.A[6] = 1.4602683E-17;
			pDim_Br_dn->Contour.A[7] = -4.1289945E-21;
			pDim_Br_dn->Contour.A[8] = 5.0353592E-25;
		}
		//else if (standNo > 7 && flagVCRdown)		//f7
		//{
		//	pDim_Br_dn->Contour.Type = 1;
		//	pDim_Br_dn->Contour.Prof.VCR.order = 6;
		//	pDim_Br_dn->Contour.A[0] = 0;
		//	pDim_Br_dn->Contour.A[1] = -3.1684754560E-03;
		//	pDim_Br_dn->Contour.A[2] = 1.0405945640E-05;
		//	pDim_Br_dn->Contour.A[3] = -1.8285482490E-08;
		//	pDim_Br_dn->Contour.A[4] = 1.7893879150E-11;
		//	pDim_Br_dn->Contour.A[5] = -9.1954435870E-15;
		//	pDim_Br_dn->Contour.A[6] = 1.9399670010E-18;
		//}

		if (pDim_Br_dn->Contour.Type == 0)
		{
			pDim_Br_dn->Contour.Prof.VCR.order = 2;
			pDim_Br_dn->Contour.A[0] = 0;
			pDim_Br_dn->Contour.A[1] = -4 * pDim_Br_dn->Contour.Prof.Con.crown / pDim_Br_dn->LenBody;
			pDim_Br_dn->Contour.A[2] = 4 * pDim_Br_dn->Contour.Prof.Con.crown / T2(pDim_Br_dn->LenBody);
		}

		SetCstPara(pMat_Br_up, pMat_Wr_up, pDim_Br_up, pDim_Wr_up, pMat_Br_dn, pMat_Wr_dn, pDim_Br_dn, pDim_Wr_dn);

		delete pMat_Br_up;
		delete pMat_Wr_up;
		delete pDim_Br_up;
		delete pDim_Wr_up;
		delete pMat_Br_dn;
		delete pMat_Wr_dn;
		delete pDim_Br_dn;
		delete pDim_Wr_dn;

		//添加支撑辊倒角
		ChambLen *= 1e3;     //支持辊倒角长度 m2mm
		double ChambHigh = 1.8;     //支持辊倒角长度 mm  无倒角可能影响收敛
		//ChambLen = 120;
		int flagDJ = 1;                 //f2支撑辊倒角
		if (standNo < 3 && flagDJ)		//f2
		{
			ChambLen = 150;              //150;
			ChambHigh = 1.5;               //1.5;
		}
		else                    //其他机架
		{
			ChambLen = 275;
			ChambHigh = 1.8;
		}

		double xN, dx;
		dx = m_LenBr / m_NB;
		double x1 = -m_LenBr / 2 + ChambLen;
		double x2 = -x1;
		for (int i = 0; i <= m_NB; i++)
		{
			xN = i * dx - m_LenBr / 2;
			if (xN < x1) {
				m_Prof_BrGrd_UP[i] -= ChambHigh * T4(xN - x1) / T4(ChambLen);
				m_Prof_BrGrd_DN[i] += ChambHigh * T4(xN - x1) / T4(ChambLen);
			}
				
			else if (xN > x2) {
				m_Prof_BrGrd_UP[i] -= ChambHigh * T4(xN - x2) / T4(ChambLen);
				m_Prof_BrGrd_DN[i] += ChambHigh * T4(xN - x2) / T4(ChambLen);
			}
			//cout<<m_Prof_BrGrd[i]<<endl;
		}

		//补偿压扁端部效应
		ChambLen = 200;     //支持辊倒角长度 m2mm
		ChambHigh = 0.05*rollingForce*1e-4 / 2000;     //支持辊倒角长度 mm
		x1 = -m_LenBr / 2 + ChambLen;
		x2 = -x1;
		for (int i = 0; i <= m_NB; i++)
		{
			xN = i * dx - m_LenBr / 2;
			if (xN < x1) {
				m_Prof_BrGrd_UP[i] -= ChambHigh * T2(xN - x1) / T2(ChambLen);
				m_Prof_BrGrd_DN[i] += ChambHigh * T2(xN - x1) / T2(ChambLen);
			}
			else if (xN > x2) {
				m_Prof_BrGrd_UP[i] -= ChambHigh * T2(xN - x2) / T2(ChambLen);
				m_Prof_BrGrd_DN[i] += ChambHigh * T2(xN - x2) / T2(ChambLen);
			}
			//cout<<m_Prof_BrGrd_UP[i]<<m_Prof_BrGrd_DN[i]<<endl;
		}

		//添加热辊形
		//CrnTherm *= 1e3;     //m2mm
		//for (int i = 0; i <= m_NB; i++)
		//{
		//	xN = fabs(i*dx/m_LenBr*2-1)-0.5;
		//	if (xN>0)
		//	{
		//		//if (xN>0.5) xN=0.5;
		//		m_Prof_WrGrd[i] += CrnTherm*(-2.031*T2(xN)-45.24*T4(xN)+228.1*T6(xN)-301.6*T8(xN));
		//	}
		//	//cout<<m_Prof_WrGrd[i]*1e3<<endl;
		//}

		//磨损和热辊形 set roll expansion and wear data
		int		n_w_br = NB_ALL + 1;
		double	WearBr_UP[NB_ALL + 1] = { 0 };				// [mm] 支撑辊磨损点数目与磨损量(半径)
		double	WearBr_DN[NB_ALL + 1] = { 0 };				// [mm] 支撑辊磨损点数目与磨损量(半径)
		int		n_w_wr = NB_ALL + 1;
		double	WearWr_UP[NB_ALL + 1] = { 0 };				// [mm] 工作辊磨损点数目与磨损量(半径)
		double	WearWr_DN[NB_ALL + 1] = { 0 };				// [mm] 支撑辊磨损点数目与磨损量(半径)
		int		n_t_br = NB_ALL + 1;
		double	TExpBr_UP[NB_ALL + 1] = { 0 };				// [mm] 支撑辊热胀点数目与热胀量(半径)
		double	TExpBr_DN[NB_ALL + 1] = { 0 };				// [mm] 支撑辊磨损点数目与磨损量(半径)
		int		n_t_wr = NB_ALL + 1;
		double	TExpWr_UP[NB_ALL + 1] = { 0 };				// [mm] 工作辊热胀点数目与热胀量(半径)
		double	TExpWr_DN[NB_ALL + 1] = { 0 };				// [mm] 支撑辊磨损点数目与磨损量(半径)

		//读入工作辊热辊形
		double kAdj_Thrm[NoStand] = { 0 };	//修正系数{ 0.8,	0.8,	0.8,	0.8,	0.8,	0.8,	0.8 }
		ifstream infile;
		infile.open("WrThrm.txt", ios::in);
		if (!infile)
		{
			cout << "open File Failed." << endl;
			system("pause");
		}
		int cnt;
		double temp[200];
		string s;
		while (getline(infile, s))
		{
			stringstream ss(s);
			cnt = 0;
			double x;
			while (ss >> x)
			{
				temp[cnt++] = x;
			}
			if (temp[0] == standNo)
			{
				for (int i = 0; i < cnt - 1; i++) {
					TExpWr_UP[i] = kAdj_Thrm[standNo] * temp[i + 1] * 1e-3;
					TExpWr_DN[i] = -TExpWr_UP[i];//文件读取需要修改
				}
					
				/*for(int i = 0; i < cnt; i++)
				printf("%.1f ", temp[i]);
				cout<<endl;
				system("pause");*/
			}
		}

		//简化的支撑辊磨损辊形
		double wear_BR[NoStand] = { 0 };	//{30, 40, 50, 60, 80, 90, 100};		//半径 um 
		double slopeRange = 200; //过渡区宽度 mm
		double slopeStart = stripWidth / 2 - 50; //过渡区起始点 距中心距离
		for (int i = 0; i <= m_NB; i++)
		{
			xN = i * dx - m_LenBr / 2;
			WearBr_UP[i] = wear_BR[standNo] * 1e-3 / (1 + exp(-(fabs(xN) - (slopeStart + slopeRange / 2)) / (slopeRange / 8)));
			WearBr_DN[i] = -wear_BR[standNo] * 1e-3 / (1 + exp(-(fabs(xN) - (slopeStart + slopeRange / 2)) / (slopeRange / 8)));
			//cout<<i<<" "<<xN<<" "<<WearBr[i]<<endl;
		}
		//工作辊磨损
		double dx_wr;
		dx_wr = m_LenWr / m_NB;
		double wear_WR[NoStand] = {0};		//{0};{3, 5, 8, 14, 11, 9, 7},涟钢{0.43, 0.5, 0.44, 0.46, 0.470, 0.480, 0.430 }
		double shiftAvg[NoStand] = { 0,0,	0,	0,	0,	0,	0 };	//窜辊平均值
		double slopeRange_wr[NoStand] = { 227.83,	226.74,	123.99,	62.99,	114.73,	118.13,	116.24 }; //{200, 200, 200, 200, 200, 200, 200};	//过渡区宽度（窜辊经过范围） mm
		double slopeStart2Edge[NoStand] = { 100, 100, 100, 100, 100, 100, 100 }; //过渡区起始点 距中心距离
		for (int i = 0; i <= m_NB; i++)
		{
			xN = i * dx_wr - m_LenWr / 2 + shiftAvg[standNo];
			//WearWr[i] = wear_WR[stdNo]*1e-3/(1+exp(-(fabs(xN)-(StripWid/2-slopeStart2Edge[stdNo]+slopeRange_wr[stdNo]/2))/(slopeRange_wr[stdNo]/8)));
			WearWr_UP[i] = wear_WR[standNo] * 1e-3 / (1 + exp(-(fabs(xN) - stripWidth / 2) / (slopeRange_wr[standNo] / 8)));
			WearWr_DN[i] = -wear_WR[standNo] * 1e-3 / (1 + exp(-(fabs(xN) - stripWidth / 2) / (slopeRange_wr[standNo] / 8)));
			//cout<<i<<" "<<xN<<" "<<WearWr[i]<<endl;
		}

		SetWTProf(n_w_br, WearBr_UP, WearBr_DN,		// [mm] 支撑辊磨损(半径)
			n_w_wr, WearWr_UP, WearWr_DN,		// [mm] 工作辊磨损(半径)
			n_t_br, TExpBr_UP, TExpBr_DN,		// [mm] 支撑辊热胀(半径)
			/*n_t_wr, */cnt - 1, TExpWr_UP, TExpWr_DN		// [mm] 工作辊热胀(半径)
		);
		

		MapRollProfile();

		//压下力支撑辊挠曲计算,弯辊力工作辊挠曲计算（辊系）
		for (int i = 0; i < m_NB; i++)
		{
			Yb_Fd_UP[i] = -(rollingForce + 2 * bendingForce)*1e-3 / 2 * (InfFunCof_flex(x_Roll[i], -m_LFrcDwn / 2, m_Kf_B, m_Ks_B) + InfFunCof_flex(x_Roll[i], m_LFrcDwn / 2, m_Kf_B, m_Ks_B));
			Yw_Fb_W_UP[i] = bendingForce * 1e-3 * (InfFunCof_flex(x_Roll[i], -m_LFrcBnd / 2 + shiftPos * 1e3, m_Kf_W, m_Ks_W) + InfFunCof_flex(x_Roll[i], m_LFrcBnd / 2 + shiftPos * 1e3, m_Kf_W, m_Ks_W));

			Yb_Fd_DN[i] = -(rollingForce + 2 * bendingForce)*1e-3 / 2 * (InfFunCof_flex(x_Roll[i], -m_LFrcDwn / 2, m_Kf_B, m_Ks_B) + InfFunCof_flex(x_Roll[i], m_LFrcDwn / 2, m_Kf_B, m_Ks_B));
			Yw_Fb_W_DN[i] = bendingForce * 1e-3 * (InfFunCof_flex(x_Roll[i], -m_LFrcBnd / 2 - shiftPos * 1e3, m_Kf_W, m_Ks_W) + InfFunCof_flex(x_Roll[i], m_LFrcBnd / 2 - shiftPos * 1e3, m_Kf_W, m_Ks_W));
		}
		//辊间力辊系系数,不随迭代变化，仅第一次迭代计算即可
		A_flex_B_q_r();
		A_flex_W_q_r();

		//第一次计算认为辊系全接触
		for (int i = 0; i < NB_ALL; i++)
		{
			flagContactUp[i] = flagContactUp_Old[i] = 1;
			StrsR2RUp[i] = (rollingForce + 2 * bendingForce)*1e-3 / m_LenBr;
			flagContactDn[i] = flagContactDn_Old[i] = 1;
			StrsR2RDn[i] = (rollingForce + 2 * bendingForce)*1e-3 / m_LenBr;
		}

	}


	//ry更新，更新工作辊辊形（轧件，需要更新），辊径（需要更新）
	double Ldn, Lup;
	int nl1, nr1, nl2, nr2;
	double dx_Wr = m_LenWr / m_NB;
	double LoutS_up = 0.5*(m_LenWr - stripWidth * 1e3) - shiftPos * 1e3 + deviation * 1e3;	//左侧工作辊伸出带钢部分的长度（上辊OS为左侧）mm
	double LoutS_dn = 0.5*(m_LenWr - stripWidth * 1e3) + shiftPos * 1e3 + deviation * 1e3;	//左侧工作辊伸出带钢部分的长度（上辊OS为左侧）mm
	for (int i = 0; i < 2*NoPointsY-1; i++)
	{
		Lup = cY[NoPointsX - 1][i] * 1e3 + LoutS_up + stripWidth * 1e3 / 2;
		Ldn = cY[NoPointsX - 1][i] * 1e3 + LoutS_dn + stripWidth * 1e3 / 2;
		nl1 = int(Lup / dx_Wr);
		nr1 = nl1 + 1;
		nl2 = int(Ldn / dx_Wr);
		nr2 = nl2 + 1;
		m_Prof_Wr_S_UP[i] = interpolate(nl1*dx_Wr, nr1*dx_Wr, m_Prof_WrAll_UP[nl1], m_Prof_WrAll_UP[nr1], Lup);
		m_Prof_Wr_S_DN[i] = interpolate(nl2*dx_Wr, nr2*dx_Wr, m_Prof_WrAll_DN[nl2], m_Prof_WrAll_DN[nr2], Ldn);
		//R_wr[i] = (m_DiaWr / 2 + (m_Prof_Wr_S_UP[i] - m_Prof_Wr_S_DN[i]) / 2 - (m_Prof_Wr_S_UP[NoPointsY - 1] - m_Prof_Wr_S_DN[NoPointsY - 1]) / 2)*1e-3;//mm2m
	}


	//弯辊力工作辊挠曲计算（轧件，需要更新），辊径（需要更新）
	for (int i = 0; i < 2 * NoPointsY - 1; i++)
	{
		Yw_Fb_S_UP[i] = bendingForce * 1e-3 * (InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, -m_LFrcBnd / 2 + shiftPos * 1e3, m_Kf_W, m_Ks_W) + InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, m_LFrcBnd / 2 + shiftPos * 1e3, m_Kf_W, m_Ks_W));
		Yw_Fb_S_DN[i] = bendingForce * 1e-3 * (InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, -m_LFrcBnd / 2 - shiftPos * 1e3, m_Kf_W, m_Ks_W) + InfFunCof_flex(cY[NoPointsX - 1][i] * 1e3 + deviation * 1e3, m_LFrcBnd / 2 - shiftPos * 1e3, m_Kf_W, m_Ks_W));
	}

	//辊间力轧件系数、轧制力系数、压扁系数随迭代变化，每次迭代重新计算
	A_flex_q_s();
	A_flex_p_r();
	A_flex_p_s();
	A_flat_p();
	
	//计算压扁影响系数
	linearFoppl();
	
	//计算工作辊与支撑辊的有效接触长度
	CalcEffectiveContactLength();
	
	//CalrollGap();
	//system("pause");
	return 0;
}
