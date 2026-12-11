// SPDX-License-Identifier: GPL-2.0-or-later
// Includes code adapted from OMR (wanglu205/OMR, src/OMR.cpp).
// See inst/NOTICE for upstream attribution and the source revision.
// Adapted for multivariable EM in MORE-MR. Package integration and this
// attribution notice were recorded on 2026-12-08.


#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#include <Rcpp.h>
using namespace Rcpp;

#include <R.h>
#include <Rmath.h>
#include <cmath>
#include <stdio.h>
#include <stdlib.h>
#include <cstring>
#include <fstream>

using namespace std;
using namespace arma;

//[[Rcpp::export()]]
arma::rowvec EM_update(int ny,arma::colvec nx,int num_snp,int num_per,arma::mat sigma,arma::colvec alpha,
    arma::colvec sigma_beta, double sigma_gamma, arma::colvec ldscore, arma::mat zscore) {
        //计算sqrt(ny)*sqrt(nx)
        int L = nx.size();
        if(L <= 0){
			throw std::runtime_error("L cannot be negative");
		}

        arma::colvec sqrt_n(L);
		for(int k =0; k < L; k++){
			sqrt_n[k] = sqrt(ny)*sqrt(nx[k]);
		}


        //计算zj的协方差阵（的第一部分）
        arma::mat Al_Ga(L+1,L+1);
        Al_Ga.zeros();
        arma::colvec alpha_2 = alpha % alpha;
        arma::mat s1 = alpha_2.t()*sigma_beta;
        double s2 = s1(0,0);//直接写(alpha_2.t()*sigma_beta)(0,0)*ny一直报错
        Al_Ga(0,0) = s2*ny+sigma_gamma*ny;
        for (int i =1; i<L+1; i++){
	        Al_Ga(0,i) = sqrt_n(i-1)*alpha(i-1)*sigma_beta(i-1);
            Al_Ga(i,0) = sqrt_n(i-1)*alpha(i-1)*sigma_beta(i-1);
	        Al_Ga(i,i) = nx(i-1)*sigma_beta(i-1);
        }

        arma::mat sigma_inv = inv(sigma);


        // //生成向量D_alpha、D_gamma以及D_alpha关于alpha求导
        arma::mat D_alpha(L+1, L);
        D_alpha.zeros();
        for (int i =0; i<L; i++){
	        D_alpha(0,i) = sqrt(ny)*alpha[i];
	        D_alpha(i+1,i) = sqrt(nx[i]);
        }


        arma::colvec D_gamma(L+1);
        D_gamma.zeros();
        D_gamma[0] = sqrt(ny);

        arma::colvec D(L+1);
        D.zeros();
        D[0] = sqrt(ny);


        //定义新变量承载循环的计算结果
        arma::colvec par_1(L);
	    par_1.zeros();
	    arma::colvec par_2(L);
	    par_2.zeros();
	    arma::colvec par_3(L);
	    par_3.zeros();
	    double par_4=0;
	    double par_5=0;
	    double par_6=0;
		arma::mat logL_col(num_snp, 2);


		for (int i = 1; i <= num_snp; i++) {
		    double lj = ldscore(i - 1);
		    double rj = lj + num_snp / num_per;

		    arma::colvec zj(L+1);
		    zj.zeros();
			for (int t = 0; t < L+1; t++){
			    zj(t) = zscore(i-1, t);
		    }

			arma::mat var_zj_inverse = inv(rj*Al_Ga + sigma);


			// uj的条件分布
			arma::mat E_uj_zj = rj * sigma_gamma*D_gamma.t()*var_zj_inverse*zj;
		    arma::mat V_uj_zj= rj * sigma_gamma - pow(rj*sigma_gamma, 2)*D_gamma.t()*var_zj_inverse*D_gamma;
		    double E_uj_uj = pow(E_uj_zj(0,0), 2) + V_uj_zj(0,0);


            //bj的条件分布
			arma::colvec E_bj_zj(L);
            E_bj_zj.zeros();
		    for (int t=0; t<L; t++){
                arma::mat p1 = ((D_alpha.col(t).t()*var_zj_inverse)*zj);
			    E_bj_zj[t] = p1(0,0)*rj*sigma_beta[t];
		    }
		    arma::colvec D_bj_zj(L);
            D_bj_zj.zeros();
		    for (int t =0; t<L; t++){
			    arma::mat p2 = (D_alpha.col(t).t()*var_zj_inverse*D_alpha.col(t));
			    D_bj_zj[t] = rj*sigma_beta[t]-pow(rj*sigma_beta[t], 2)*p2(0,0);
		    }
		    arma::colvec E_bj_bj(L);
            E_bj_bj.zeros();
		    for (int t=0; t<L; t++){
			    E_bj_bj[t] = pow(E_bj_zj[t], 2) + D_bj_zj[t];
		    }


            // alpha估计值的计算
			arma::colvec alpha_num_1(L);
            alpha_num_1.zeros();
		    for (int t=0; t<L; t++){
			    alpha_num_1[t] = (D.t()*sigma_inv*zj*E_bj_zj[t]/lj)[0];
		    }
		    arma::colvec alpha_num_2(L);
            alpha_num_2.zeros();
		    for (int t=0; t<L; t++){
			    alpha_num_2[t] = (D.t()*sigma_inv*D_gamma*E_uj_zj*E_bj_zj[t]/lj)[0];
		    }
		    arma::colvec alpha_num_3(L);
            alpha_num_3.zeros();
		    // for(int t=0; t<L; t++){
			//     for(int k=0; k<L; k++){
			//         alpha_num_3[t] += sqrt_n[k]*sigma_inv(0,k+1)*E_bj_zj[k]*E_bj_zj[t]/lj;
		    //     }
		    // }
			for (int t=0; t<L; t++){
				for(int k=0; k<L; k++){
					alpha_num_3[t] += ny*sigma_inv(0,0)*alpha[k]*E_bj_zj[k]*E_bj_zj[t]/lj + sqrt_n[k]*sigma_inv(0, k+1)*E_bj_zj[k]*E_bj_zj[t]/lj;
				}
				alpha_num_3[t] = alpha_num_3[t] - (ny*sigma_inv(0,0)*alpha[t] + sqrt_n[t]*sigma_inv(0, t+1))*E_bj_zj[t]*E_bj_zj[t]/lj;
			}

			arma::colvec alpha_num_4(L);
			for (int t=0; t<L; t++) {
				alpha_num_4[t] = sqrt_n[t]*sigma_inv(0,t+1)*E_bj_bj[t]/lj ;
			}


            arma::colvec alpha_num(L);
            alpha_num.zeros();
		    alpha_num = alpha_num_1-alpha_num_2-alpha_num_3-alpha_num_4;


            arma::colvec alpha_den(L);
            alpha_den.zeros();
			for (int t=0; t<L; t++){
				alpha_den[t] = ny*sigma_inv(0,0)*E_bj_bj[t]/lj;
			}

			// sigma_beta估计值的计算
			arma::colvec sigma_beta_hat(L);
            sigma_beta_hat.zeros();
		    for(int t=0; t<L; t++){
			    sigma_beta_hat[t] =  E_bj_bj[t]/rj/lj;
		    }

            // sigma_gamma估计值的计算
			double sigma_gamma_hat = E_uj_uj/rj/lj;

		    arma::mat mar_like = -zj.t()*var_zj_inverse*zj / lj + log(det(var_zj_inverse)) / lj ;
			// if (i == 1){
			// 	std::cout << "zj:" << endl;
			// 	std::cout << zj << endl;
			// 	std::cout << "var_zj_inverse:" << endl;
			// 	std::cout << var_zj_inverse << endl;
			// 	std::cout << "log(det(var_zj_inverse))" << endl;
			// 	std::cout << log(det(var_zj_inverse)) << endl;
			// 	std::cout << "lj" << endl;
			// 	std::cout << lj << endl;
			// 	std::cout << "mar_like = -zj.t()*var_zj_inverse*zj / lj + log(det(var_zj_inverse)) / lj:" << endl;
			// 	std::cout << mar_like << endl;
			// }

            par_1 += alpha_num;
		    par_2 += alpha_den;
		    par_3 += sigma_beta_hat;
		    par_4 += sigma_gamma_hat;
		    par_5 += mar_like(0,0)/2;
		    par_6 += 1/lj;
        }


		arma::colvec alpha_update(L);
	    for(int t=0; t<L; t++){
		    alpha_update[t] = par_1[t]/par_2[t];
	    }

	    arma::colvec sigma_beta_update(L);
	    for(int t=0; t<L; t++){
		    sigma_beta_update[t] = par_3[t]/par_6;
	    }

	    double sigma_gamma_update = par_4/par_6;

	    double logL = par_5;

		arma::colvec out_pre(2);
        out_pre[0] = sigma_gamma_update;
        out_pre[1] = logL;

        arma::rowvec out;
		out.zeros();
        out = arma::join_cols(alpha_update, sigma_beta_update, out_pre).t();

		return (out);
}
