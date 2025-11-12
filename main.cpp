#include <iostream>
// #include <igl/opengl/glfw/Viewer.h>
#include <omp.h>
#include <sstream>
#include <regex>
#include <array>
#include <igl/readOBJ.h>
#include <igl/readSTL.h>
#include <igl/writeOBJ.h>
#include <cstdio>
#include <cstdlib>
#include <Eigen/Dense>
#include <tuple>
#include <iostream>
#include <igl/writeOBJ.h>
#include <igl/writeSTL.h>
#include <fstream>


#include "HybridManufacturing.h"

#include <vector>
//#include <io.h>

#include <filesystem>
#include <stdexcept>
#include <thread>
#include <future>
#include <algorithm>
#include <chrono>
#include <random>
#include <iomanip>

using namespace std;
namespace fs = std::filesystem;


// 读取整个文件为字符串
static string readFileAll(const string& path)
{
    ifstream ifs(path);
    if (!ifs.is_open())
        return "";
    stringstream buffer;
    buffer << ifs.rdbuf();
    return buffer.str();
}

array<double, 4> getCutters2(const string& model_id)
{
    // 优先读取工作区根目录下的 all_model.json；如不存在则回退到 deepmill_test/all_model.json
    string jsonText = readFileAll("all_model.json");
    if (jsonText.empty())
    {
        jsonText = readFileAll("deepmill_test/all_model.json");
    }
    if (jsonText.empty())
    {
        throw runtime_error("无法读取 all_model.json 文件（根目录或 deepmill_test/ 下均不存在或为空）");
    }

    // 构造用于查找 "<model_id>": { ... "cutter": [ ... ] } 的正则
    // 使用 [\s\S]*? 以跨行非贪婪匹配到 cutter 字段
    string pattern = string("\"") + model_id + "\"\\s*:\\s*\\{[\\s\\S]*?\"cutter\"\\s*:\\s*\\[([^\\]]+)\\]";
    regex rgx(pattern);
    smatch match;
    if (!regex_search(jsonText, match, rgx) || match.size() < 2)
    {
        throw runtime_error("未在 JSON 中找到 model_id=" + model_id + " 对应的 cutter 数组");
    }

    string cuttersBody = match[1].str(); // 括号内内容：用逗号分隔的数字，可能跨行

    // 解析数字
    array<double, 4> result{ 0, 0, 0, 0 };
    string token;
    stringstream ss(cuttersBody);
    int i = 0;
    while (getline(ss, token, ',') && i < 4)
    {
        // 去除前后空白
        size_t start = token.find_first_not_of(" \t\r\n");
        size_t end = token.find_last_not_of(" \t\r\n");
        string trimmed = (start == string::npos) ? string() : token.substr(start, end - start + 1);
        try
        {
            result[i] = trimmed.empty() ? 0.0 : stod(trimmed);
        }
        catch (const exception&)
        {
            throw runtime_error("解析 cutter 数组失败：包含非数字内容（model_id=" + model_id + ")");
        }
        ++i;
    }
    if (i != 4)
    {
        throw runtime_error("cutter 数组元素数量不足 4（model_id=" + model_id + ")");
    }

    return result;
}
std::vector<Eigen::Matrix3d> load_matrices(const std::string& filename)
{
    std::ifstream in(filename);
    std::vector<Eigen::Matrix3d> matrices;
    double v[9];
    while (in)
    {
        for (int i = 0; i < 9; ++i)
            in >> v[i];
        if (in)
        {
            Eigen::Matrix3d m;
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    m(r, c) = v[r * 3 + c];
            matrices.push_back(m);
        }
    }
    return matrices;
}
void printMatrices(const std::vector<Eigen::Matrix3d>& mats, const std::string& name = "matrices")
{
    std::cout << "Printing " << name << " (" << mats.size() << " matrices):\n";
    for (size_t i = 0; i < mats.size(); ++i)
    {
        std::cout << "Matrix " << i << ":\n"
            << mats[i] << "\n\n";
    }
}
//===========================������дһ������

// ��ȡĿ¼���������ļ��������ļ���ͬ�����ļ�·��
// ����: E:/done (Ŀ¼����0001��0002�����ļ���)
// ���: ["E:/done/0001/0001", "E:/done/0002/0002"]
vector<string> get_subfolder_same_name_files(const string& dir_path)
{
    vector<string> file_paths;

    try
    {
        // ���Ŀ¼�Ƿ����
        if (!fs::exists(dir_path) || !fs::is_directory(dir_path))
        {
            std::cerr << "Directory does not exist or is not a directory: " << dir_path << std::endl;
            return file_paths;
        }

        // ����Ŀ¼�е�������Ŀ
        for (const auto& entry : fs::directory_iterator(dir_path))
        {
            if (entry.is_directory())
            {
                // ��ȡ��Ŀ¼����
                string subfolder_name = entry.path().filename().string();

                // ��������·����������չ����
                string base_path = entry.path().string() + "/" + subfolder_name;
                std::replace(base_path.begin(), base_path.end(), '\\', '/');

                // ����Ƿ����ͬ���ļ�
                vector<string> possible_extensions = { "", ".obj", ".stl", ".txt", ".dat" };
                bool found = false;

                for (const auto& ext : possible_extensions)
                {
                    string full_file_path = entry.path().string() + "/" + subfolder_name + ext;
                    if (fs::exists(full_file_path) && fs::is_regular_file(full_file_path))
                    {
                        // ֻ���ز�����չ����·��
                        file_paths.push_back(base_path);
                        found = true;
                        break;
                    }
                }

                // ���û�ҵ�ͬ���ļ�����Ȼ���ӻ���·��
                if (!found)
                {
                    file_paths.push_back(base_path);
                }
            }
        }

        std::sort(file_paths.begin(), file_paths.end());
    }
    catch (const fs::filesystem_error& ex)
    {
        std::cerr << "Filesystem error: " << ex.what() << std::endl;
    }
    catch (const std::exception& ex)
    {
        std::cerr << "Error: " << ex.what() << std::endl;
    }

    return file_paths;
}
std::vector<std::string> remap_paths(const std::string& target_dir,
    const std::vector<std::string>& src_paths)
{
    std::vector<std::string> result;

    try
    {
        for (const auto& path_str : src_paths)
        {
            fs::path p(path_str);
            std::string parent_name = p.parent_path().filename().string();

            std::string file_name = p.filename().string();

            // ��·��
            fs::path new_path = fs::path(target_dir) / parent_name / file_name;

            // ȷ��Ŀ¼���ڣ�ֻ������һ��Ŀ¼��
            fs::create_directories(new_path.parent_path());

            // ͳһ·���ָ���Ϊ '/'
            std::string new_path_str = new_path.string();
            std::replace(new_path_str.begin(), new_path_str.end(), '\\', '/');

            result.push_back(new_path_str);
        }

        std::sort(result.begin(), result.end());
    }
    catch (const fs::filesystem_error& ex)
    {
        std::cerr << "Filesystem error: " << ex.what() << std::endl;
    }
    catch (const std::exception& ex)
    {
        std::cerr << "Error: " << ex.what() << std::endl;
    }

    return result;
}
void print_file_paths(const vector<string>& file_paths)
{
    if (file_paths.empty())
    {
        cout << "No file paths found." << endl;
        return;
    }

    cout << "Found " << file_paths.size() << " file path(s):" << endl;
    for (size_t i = 0; i < file_paths.size(); ++i)
    {
        cout << i + 1 << ". " << file_paths[i] << endl;
    }
}
int test_one_model_1(string input_dir, string out_dir){
    cutter cutting_tool;
    cutting_tool.cylinder_r = 1.5;                 // 1.5
    cutting_tool.cylinder_height = 6;              // 25
    cutting_tool.ball_r = cutting_tool.cylinder_r; // 1.5
    cutting_tool.carriage_r = 0;                   // 25
    cutting_tool.carriage_height = 0;              // 30
    std::uniform_real_distribution<> dis(1, 2);        // 0.5, 4)
    std::uniform_real_distribution<> dis2(15.0, 25.0); // 0.5, 8)
    std::uniform_real_distribution<> dis3(20, 40);     // 20, 30)
    std::uniform_real_distribution<> dis4(15.0, 25.0); // 0.5, 8)
    std::random_device rd1, rd2, rd3, rd4;
    std::mt19937 gen1(rd1());
    std::mt19937 gen2(rd2());
    std::mt19937 gen3(rd3());
    std::mt19937 gen4(rd4());
    vector<string> all_obj_files = get_subfolder_same_name_files("/public/home/zhangxiao005/chensan/test");
    vector<string> remap_paths_1 = remap_paths("/public/home/zhangxiao005/chensan/test_done_1", all_obj_files);
    print_file_paths(all_obj_files);
    print_file_paths(remap_paths_1);
    for (int file_idx = 0; file_idx < static_cast<int>(all_obj_files.size()); file_idx++)
    {
        string file_name = all_obj_files[file_idx];
        string file_name2 = file_name.substr(file_name.size() - 4);
        cout << "================================================" << endl;
        cout << file_name2 << endl;
        cout << "================================================" << endl;
        Eigen::MatrixXd V1;
        Eigen::MatrixXi F1;
        Eigen::MatrixXd N1;
        clock_t start_time_collision = clock();
        cutting_tool.cylinder_r = 1.46368;
        cutting_tool.ball_r = cutting_tool.cylinder_r;
        cutting_tool.cylinder_height = 15.3158;
        cutting_tool.carriage_r = 23.442;
        cutting_tool.carriage_height = 17.2166;
        string path_obj = file_name + ".obj";
        igl::readOBJ(path_obj, V1, F1);
        igl::per_vertex_normals(V1, F1, N1);
        file_name = remap_paths_1[file_idx];
        HybridManufacturing obj_1(file_name, "origin", V1, F1, N1);
        obj_1.open_vis_voronoi = 1;
        obj_1.open_vis_red_points = 1;
        obj_1.open_vis_green_points = 0;
        obj_1.open_vis_stair_case = 0;
        obj_1.open_change_orientation = 0;
        obj_1.open_count_red_points = 1;
        obj_1.open_calculate_collision_points = 0;
        obj_1.open_keep_points = 1;
        obj_1.if_keep_other_info = 1;
        obj_1.if_debug = false;
        obj_1.GetVoronoiCells();
        double a = obj_1.OritationScore(cutting_tool);
        cout<<"The ratio is: "<<a<<endl;
        cout << "=========================finish  " << file_name << "=========================\n"
            << endl;
    }

    //40s
    return 0; // ����return���


}
int test_one_model(string input_dir, string out_dir){
    auto start_time = std::chrono::high_resolution_clock::now();
    cutter cutting_tool;
    cutting_tool.cylinder_r = 1.5;                 // 1.5
    cutting_tool.cylinder_height = 15;              // 25
    cutting_tool.ball_r = cutting_tool.cylinder_r; // 1.5
    cutting_tool.carriage_r = 20;                   // 25
    cutting_tool.carriage_height = 20;              // 30
    std::uniform_real_distribution<> dis(1, 2);        // 0.5, 4)
    std::uniform_real_distribution<> dis2(15.0, 25.0); // 0.5, 8)
    std::uniform_real_distribution<> dis3(20, 40);     // 20, 30)
    std::uniform_real_distribution<> dis4(15.0, 25.0); // 0.5, 8)
    std::random_device rd1, rd2, rd3, rd4;
    std::mt19937 gen1(rd1()); // ��һ��������
    std::mt19937 gen2(rd2());
    std::mt19937 gen3(rd3());
    std::mt19937 gen4(rd4());
    vector<string> all_obj_files = get_subfolder_same_name_files(input_dir);
    vector<string> remap_paths_1 = remap_paths(out_dir, all_obj_files);
    print_file_paths(all_obj_files);
    print_file_paths(remap_paths_1);
    for (int file_idx = 0; file_idx < static_cast<int>(all_obj_files.size()); file_idx++)
    {
        string file_name = all_obj_files[file_idx];
        string file_name2 = file_name.substr(file_name.size() - 4);
        cout << "================================================" << endl;
        cout << file_name2 << endl;
        cout << "================================================" << endl;
        Eigen::MatrixXd V1;
        Eigen::MatrixXi F1;
        Eigen::MatrixXd N1;
        clock_t start_time_collision = clock();

        string path_obj = file_name + ".obj";
        igl::readOBJ(path_obj, V1, F1);
        igl::per_vertex_normals(V1, F1, N1);
        file_name = remap_paths_1[file_idx];

        HybridManufacturing obj_1(file_name, "origin", V1, F1, N1);
        obj_1.open_vis_voronoi = 0;
        obj_1.open_vis_red_points = 0;
        obj_1.open_vis_green_points = 0;
        obj_1.open_vis_stair_case = 0;
        obj_1.open_change_orientation = 0;
        obj_1.open_count_red_points = 0;
        obj_1.open_calculate_collision_points = 0;
        obj_1.open_keep_points = 0;
        obj_1.if_keep_other_info = 0;
        obj_1.if_debug = false;
        obj_1.GetVoronoiCells();
        double a = obj_1.OritationScore(cutting_tool);
        cout<<"The ratio is: "<<a<<endl;
        cout << "=========================finish  " << file_name << "=========================\n"
            << endl;
        cout << "=========================finish  " << file_name << "=========================\n"
            << endl;
    } // �������Ƴ�����ķֺ�

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);

    // ת��ΪСʱ:����:��.�����ʽ
    auto total_ms = duration.count();
    auto hours = total_ms / (1000 * 60 * 60);
    auto minutes = (total_ms % (1000 * 60 * 60)) / (1000 * 60);
    auto seconds = (total_ms % (1000 * 60)) / 1000;
    auto ms = total_ms % 1000;

    cout << "\n===========================================" << endl;
    cout << "�������������!" << endl;
    cout << "����������ʱ��: " << hours << ":"
        << std::setfill('0') << std::setw(2) << minutes << ":"
        << std::setfill('0') << std::setw(2) << seconds << "."
        << std::setfill('0') << std::setw(3) << ms << endl;
    cout << "===========================================" << endl;

    return 0; // ����return���

}
int test_all_model(const string input_dir, const string output_dir)
{
    auto start_time = std::chrono::high_resolution_clock::now();

    cutter cutting_tool;
    cutting_tool.cylinder_r = 1.5;                 // 1.5
    cutting_tool.cylinder_height = 15;              // 25
    cutting_tool.ball_r = cutting_tool.cylinder_r; // 1.5
    cutting_tool.carriage_r = 20;                   // 25
    cutting_tool.carriage_height = 20;              // 30

    std::uniform_real_distribution<> dis(1, 2);        // 0.5, 4)
    std::uniform_real_distribution<> dis2(15.0, 25.0); // 0.5, 8)
    std::uniform_real_distribution<> dis3(20, 40);     // 20, 30)
    std::uniform_real_distribution<> dis4(15.0, 25.0); // 0.5, 8)
    std::random_device rd1, rd2, rd3, rd4;
    std::mt19937 gen1(rd1()); // ��һ��������
    std::mt19937 gen2(rd2()); 
    std::mt19937 gen3(rd3()); 
    std::mt19937 gen4(rd4()); 

    std::vector<Eigen::Matrix3d> all_rotMatrix = load_matrices("/public/home/zhangxiao005/chensan/matric.txt");
    vector<string> all_obj_files = get_subfolder_same_name_files(input_dir);
    vector<string> remap_paths_1 = remap_paths(output_dir, all_obj_files);
    printMatrices(all_rotMatrix);
    print_file_paths(all_obj_files);
    print_file_paths(remap_paths_1);

    for (int file_idx = 0; file_idx < static_cast<int>(all_obj_files.size()); file_idx++)
    {
        string file_name = all_obj_files[file_idx];
        string file_name2 = file_name.substr(file_name.size() - 4);
        cout << "================================================" << endl;
        cout << file_name2 << endl;
        cout << "================================================" << endl;
        Eigen::MatrixXd V1;
        Eigen::MatrixXi F1;
        Eigen::MatrixXd N1;
        clock_t start_time_collision = clock();
        string path_obj = file_name + ".obj";

        igl::readOBJ(path_obj, V1, F1);
        igl::per_vertex_normals(V1, F1, N1);
        file_name = remap_paths_1[file_idx];
        ofstream outfile(file_name + ".txt");
        if (!outfile) {
        cerr << "Cannot open file for writing!" << endl;
        return 1;
        }

        
        HybridManufacturing obj_1(file_name, "origin", V1, F1, N1);
        obj_1.open_vis_voronoi = 0;
        obj_1.open_vis_red_points = 0;
        obj_1.open_vis_green_points = 0;
        obj_1.open_vis_stair_case = 0;
        obj_1.open_change_orientation = 0;
        obj_1.open_count_red_points = 0;
        obj_1.open_calculate_collision_points = 0;
        obj_1.open_keep_points = 0;
        obj_1.if_keep_other_info = 0;
        obj_1.if_debug = false;

        int max_iterations = all_rotMatrix.size();
        vector<double> result;
        result.resize(max_iterations + 1, 0.0);
        #pragma omp parallel for
        for (int i = 0; i < max_iterations; i++)
        {
            clock_t start_time_collision_inner = clock();
            Eigen::MatrixXd V;
            Eigen::MatrixXi F;
            Eigen::MatrixXd N;
            Eigen::Matrix3d rotation_matrix = all_rotMatrix[i];
            V = V1 * rotation_matrix.transpose();
            N = N1 * rotation_matrix.transpose();
            F = F1;
            string index = std::to_string(i);
            HybridManufacturing obj_2(file_name, index, V, F, N);
            obj_2.open_vis_voronoi = 0;
            obj_2.open_vis_red_points = 0;
            obj_2.open_vis_green_points = 0;
            obj_2.open_vis_stair_case = 0;
            obj_2.open_change_orientation = 0;
            obj_2.open_count_red_points = 0;
            obj_2.open_calculate_collision_points = 0;
            obj_2.open_keep_points = 0;
            obj_2.if_keep_other_info = 0;
            obj_2.if_debug = false;

            obj_2.GetVoronoiCells();
            double a = obj_2.OritationScore(cutting_tool);
            result[i] = a;
        } // �������Ƴ�����ķֺ�
        obj_1.GetVoronoiCells();
        double b = obj_1.OritationScore(cutting_tool);
        result[max_iterations] = b;
        cout << "=========================finish  " << file_name << "=========================\n"<< endl;
        for(int i = 0 ;i <result.size();i++){
            cout<<"index "<<i <<" :" <<result[i]<<endl;
            outfile<<"index "<<i <<" :" <<result[i]<<endl;
            
        }
        outfile.close();
        
    } // �������Ƴ�����ķֺ�
    

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);

    // ת��ΪСʱ:����:��.�����ʽ
    auto total_ms = duration.count();
    auto hours = total_ms / (1000 * 60 * 60);
    auto minutes = (total_ms % (1000 * 60 * 60)) / (1000 * 60);
    auto seconds = (total_ms % (1000 * 60)) / 1000;
    auto ms = total_ms % 1000;

    cout << "\n===========================================" << endl;
    cout << "�������������!" << endl;
    cout << "����������ʱ��: " << hours << ":"
        << std::setfill('0') << std::setw(2) << minutes << ":"
        << std::setfill('0') << std::setw(2) << seconds << "."
        << std::setfill('0') << std::setw(3) << ms << endl;
    cout << "===========================================" << endl;

    return 0; // ����return���
}
int score_release(const string input_dir , const string output_dir){

}
int score_test(const string input_dir , const string output_dir){
    auto start_time = std::chrono::high_resolution_clock::now();

    cutter cutting_tool;
    cutting_tool.cylinder_r = 1.5;                 // 1.5
    cutting_tool.cylinder_height = 15;              // 25
    cutting_tool.ball_r = cutting_tool.cylinder_r; // 1.5
    cutting_tool.carriage_r = 20;                   // 25
    cutting_tool.carriage_height = 20;              // 30


    std::vector<Eigen::Matrix3d> all_rotMatrix = load_matrices("/public/home/zhangxiao005/chensan/matric.txt");
    vector<string> all_obj_files = get_subfolder_same_name_files(input_dir);
    vector<string> remap_paths_1 = remap_paths(output_dir, all_obj_files);
    printMatrices(all_rotMatrix);
    print_file_paths(all_obj_files);
    print_file_paths(remap_paths_1);

    for (int file_idx = 0; file_idx < static_cast<int>(all_obj_files.size()); file_idx++)
    {
        string file_name = all_obj_files[file_idx];
        string file_name2 = file_name.substr(file_name.size() - 4);
        cout << "================================================" << endl;
        cout << file_name2 << endl;
        cout << "================================================" << endl;
        Eigen::MatrixXd V1;
        Eigen::MatrixXi F1;
        Eigen::MatrixXd N1;
        clock_t start_time_collision = clock();
        string path_obj = file_name + ".obj";
        igl::readOBJ(path_obj, V1, F1);
        igl::per_vertex_normals(V1, F1, N1);
        file_name = remap_paths_1[file_idx];
        HybridManufacturing obj_1(file_name, "origin", V1, F1, N1,"/public/home/zhangxiao005/chensan/matric.txt");
        obj_1.open_vis_voronoi = 0;
        obj_1.open_vis_red_points = 0;
        obj_1.open_vis_green_points = 0;
        obj_1.open_vis_stair_case = 0;
        obj_1.open_change_orientation = 0;
        obj_1.open_count_red_points = 0;
        obj_1.open_calculate_collision_points = 0;
        obj_1.open_keep_points = 0;
        obj_1.if_keep_other_info = 0;
        obj_1.if_debug = false;
        obj_1.GetVoronoiCells();
        cout<<obj_1.OritationScore(cutting_tool)<<endl;
         vector<double> result= obj_1.all_oritation_score(cutting_tool);
        cout << "=========================finish  " << file_name << "=========================\n"<< endl;
        for(int i = 0 ;i <result.size();i++){
            cout<<"index "<<i <<" :" <<result[i]<<endl;
        }
        
        

    } 
    

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(end_time - start_time);

    // ת��ΪСʱ:����:��.�����ʽ
    auto total_ms = duration.count();
    auto hours = total_ms / (1000 * 60 * 60);
    auto minutes = (total_ms % (1000 * 60 * 60)) / (1000 * 60);
    auto seconds = (total_ms % (1000 * 60)) / 1000;
    auto ms = total_ms % 1000;

    cout << "\n===========================================" << endl;
    cout << "�������������!" << endl;
    cout << "����������ʱ��: " << hours << ":"
        << std::setfill('0') << std::setw(2) << minutes << ":"
        << std::setfill('0') << std::setw(2) << seconds << "."
        << std::setfill('0') << std::setw(3) << ms << endl;
    cout << "===========================================" << endl;

    return 0; // ����return���
}
int main(){
   test_all_model("/public/home/zhangxiao005/chensan/test","/public/home/zhangxiao005/chensan/test_done_1");
    return 0;
}