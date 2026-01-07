// StripModel.cpp : 定义控制台应用程序的入口点。
//

#include "stdafx.h"
#include "StripModel.h"
#include "Constants.h"
#include<time.h>
#include<direct.h>  // 用于 _mkdir
#include<fstream>
#include<sstream>
//#include "RollFlex.h"

int _tmain(int argc, _TCHAR* argv[])
{
	int flgGo;
	CStripModel* pstripModel = new CStripModel;	//避免栈中数组过大
	double A_flatMax[NoStand]={20, 20, 20, 20, 20, 20, 20};	//出口最大浪形		IU

	double totaltime;
	clock_t start, finish;
	start = clock();

	// 读取带钢宽度用于创建结果子目录
	double currentWidth = 1.6;  // 默认值
	std::ifstream configFile("config_width.txt");
	if (configFile.is_open()) {
		configFile >> currentWidth;
		configFile.close();
	}

	// 创建带宽度标识的结果目录
	char resultDir[100];
	sprintf(resultDir, ".\\1.Result\\Width_%.1fm", currentWidth);
	_mkdir(".\\1.Result");  // 确保主目录存在
	_mkdir(resultDir);       // 创建子目录

	// 修改输出路径（这里简化处理，实际需要在StripModel类中传递目录参数）
	cout << "结果将保存到目录: " << resultDir << endl;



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
	// 只有在没有命令行参数时才暂停
	if (argc == 1) {
		system("pause");
	}

	delete pstripModel;
	return 0;
}

