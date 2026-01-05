// StripModel.cpp : 定义控制台应用程序的入口点。
//

#include "stdafx.h"
#include "StripModel.h"
#include "Constants.h"
#include<time.h>
//#include "RollFlex.h"

int _tmain(int argc, _TCHAR* argv[])
{
	int flgGo;
	CStripModel* pstripModel = new CStripModel;	//避免栈中数组过大
	double A_flatMax[NoStand]={20, 20, 20, 20, 20, 20, 20};	//出口最大浪形		IU

	double totaltime;
	clock_t start, finish;
	start = clock();

	for (int stand = NoStand_Start - 1; stand< NoStand_End; stand++)
	{
		flgGo=0;
		pstripModel->Initial(stand);
		while (flgGo==0)
		{
			flgGo = pstripModel->Setup();
		}
		//system("pause");

		//机架间浪形到凸度的变化，估计值
		double kReduce=0;	//越小，越多平坦度转换为凸度
		double f2f4max = max(abs(pstripModel->f2Out), abs(pstripModel->f4Out));
		A_flatMax[stand]=0;///////////都转换为凸度，对结果影响很小
		/*if (f2f4max>A_flatMax[stand])
		kReduce=A_flatMax[stand]/f2f4max;*/
		for (int j=0;j<2*NoPointsY-1;j++)
		{
			pstripModel->t_profileIn[j]=(0.5*(1-kReduce)*pstripModel->flatOut[j]*1e-5+1)*pstripModel->thickOut[j];	//蠕变：长度应变转换为宽度与厚度应变
			pstripModel->t_flatnessIn[j]=kReduce*pstripModel->flatOut[j];
		}
	}

	finish = clock();
	totaltime = (double)(finish - start) / 1e3;
	cout << "运行总时间为" << totaltime << "秒！" << endl;
	system("pause");

	delete pstripModel;
	return 0;
}

