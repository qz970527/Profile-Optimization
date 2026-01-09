// StripModel.cpp : 定义控制台应用程序的入口点。
//

#include "stdafx.h"
#include "StripModel.h"
#include "Constants.h"
#include<time.h>
#include<direct.h>  // 用于 _mkdir
#include<fstream>
#include<sstream>
#include<vector>    // 用于 std::vector
#include<numeric>   // 用于 std::accumulate
#include<algorithm> // 用于 std::max_element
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

	// ==================== OPTIMIZATION OBJECTIVES ====================
	// Variables to store objective function values for NSGA-III optimization
	double T1_target = 1.0e6;  // Contact Length objective (F3 stand): 接触长度 - 带钢宽度
	double T2_target = 1.0e6;  // Roll-to-Roll Pressure objective (F3 stand): 压力比

	for (int stand = NoStand_Start - 1; stand< NoStand_End; stand++)
	{
		flgGo=0;
		pstripModel->Initial(stand);
		while (flgGo==0)
		{
			flgGo = pstripModel->Setup();
		}
		
		// Extract objectives from F3 stand (index 2, which is the 3rd stand)
		if (stand == 2) {  // F3 stand (0-based: F1=0, F2=1, F3=2)
			
			// ===== T1: 辊间接触总长度 - 带钢宽度 =====
			// 读取Results.csv获取接触长度数据
			char filename_results[100];
			sprintf(filename_results, ".\\1.Result\\0.Results.csv");
			std::ifstream resultsFile(filename_results);
			
			if (resultsFile.is_open()) {
				std::string line;
				std::getline(resultsFile, line);  // Skip header
				
				// 读取到F3机架的数据（第3行，跳过2行）
				for (int i = 0; i < stand + 1; i++) {
					std::getline(resultsFile, line);
				}
				
				if (!line.empty()) {
					// 解析CSV行，提取接触长度和带钢宽度
					std::istringstream iss(line);
					std::string token;
					std::vector<std::string> tokens;
					
					while (std::getline(iss, token, ',')) {
						tokens.push_back(token);
					}
					
					// CSV格式：Width, hIn, hOut, ..., 上辊系接触长度(mm), 下辊系接触长度(mm), ...
					// 根据outputTotal()函数，接触长度在第25-26列（0-based: 24, 25）
					if (tokens.size() > 25) {
						double strip_width_mm = std::atof(tokens[0].c_str());  // 第1列：Width
						double contact_length_up = std::atof(tokens[24].c_str());  // 第25列：上辊系接触长度
						double contact_length_dn = std::atof(tokens[25].c_str());  // 第26列：下辊系接触长度
						
						// T1 = 平均接触长度 - 带钢宽度
						double avg_contact_length = (contact_length_up + contact_length_dn) / 2.0;
						T1_target = fabs(avg_contact_length - strip_width_mm);
						
						cout << "F3 Stand Objectives:" << endl;
						cout << "  Strip Width = " << strip_width_mm << " mm" << endl;
						cout << "  Upper Contact Length = " << contact_length_up << " mm" << endl;
						cout << "  Lower Contact Length = " << contact_length_dn << " mm" << endl;
						cout << "  Avg Contact Length = " << avg_contact_length << " mm" << endl;
						cout << "  T1 (Contact - Width) = " << T1_target << " mm" << endl;
					}
				}
				resultsFile.close();
			} else {
				cout << "Warning: Cannot open Results.csv for T1 calculation" << endl;
			}
			
			// ===== T2: 辊间压力比 (最大压力/平均压力) =====
			// 读取R2Rpres文件
			char filename_r2r[100];
			sprintf(filename_r2r, ".\\1.Result\\7.R2Rpres_F%d.csv", stand + 1);
			std::ifstream r2rFile(filename_r2r);
			
			if (r2rFile.is_open()) {
				std::string line;
				std::getline(r2rFile, line);  // Skip first line (position coordinates)
				std::getline(r2rFile, line);  // Read upper roll pressure line
				
				if (!line.empty()) {
					// 解析压力数据
					std::istringstream iss(line);
					std::string token;
					std::vector<double> pressure_values;
					
					// Skip first column (label)
					std::getline(iss, token, ',');
					
					// Read pressure values
					while (std::getline(iss, token, ',')) {
						double val = std::atof(token.c_str());
						if (val > 0.0) {  // Only consider contact region (pressure > 0)
							pressure_values.push_back(val);
						}
					}
					
					if (pressure_values.size() > 0) {
						double max_pressure = *std::max_element(pressure_values.begin(), pressure_values.end());
						double sum_pressure = std::accumulate(pressure_values.begin(), pressure_values.end(), 0.0);
						double avg_pressure = sum_pressure / pressure_values.size();
						
						T2_target = (avg_pressure > 0) ? (max_pressure / avg_pressure) : 1e6;
						
						cout << "  Max Pressure = " << max_pressure << " MPa" << endl;
						cout << "  Avg Pressure = " << avg_pressure << " MPa" << endl;
						cout << "  T2 (Pressure Ratio) = " << T2_target << endl;
					} else {
						T2_target = 1e6;  // Penalty: no contact
						cout << "  T2 = " << T2_target << " (No contact region)" << endl;
					}
				}
				r2rFile.close();
			} else {
				cout << "Warning: Cannot open R2Rpres file for T2 calculation" << endl;
			}
		}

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
	
	// ==================== OUTPUT OBJECTIVES FOR OPTIMIZATION ====================
	// Output in a format that can be easily parsed by Python optimization script
	cout << "===OPTIMIZATION_OBJECTIVES===" << endl;
	cout << "T1_target," << T1_target << endl;
	cout << "T2_target," << T2_target << endl;
	cout << "===END_OPTIMIZATION_OBJECTIVES===" << endl;
	
	// Comment out system pause to prevent blocking during optimization
	// if (argc == 1) {
	// 	system("pause");
	// }

	delete pstripModel;
	return 0;
}

