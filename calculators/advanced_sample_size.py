import numpy as np
from scipy import stats


class SampleSizeCalculator:
    def ttest_independent(self, effect_size, alpha=0.05, power=0.8, ratio=1.0):
        z_alpha = stats.norm.ppf(1 - alpha/2)
        z_beta = stats.norm.ppf(power)
        
        n_per_group = ((z_alpha + z_beta) ** 2 * 2) / (effect_size ** 2)
        n1 = int(np.ceil(n_per_group))
        n2 = int(np.ceil(n_per_group * ratio))
        
        return {"n1": n1, "n2": n2, "total": n1 + n2}
    
    def ttest_paired(self, effect_size, alpha=0.05, power=0.8):
        z_alpha = stats.norm.ppf(1 - alpha/2)
        z_beta = stats.norm.ppf(power)
        
        n = ((z_alpha + z_beta) ** 2) / (effect_size ** 2)
        return {"n": int(np.ceil(n))}
    
    def chisquare(self, p1, p2, alpha=0.05, power=0.8):
        z_alpha = stats.norm.ppf(1 - alpha/2)
        z_beta = stats.norm.ppf(power)
        
        p_avg = (p1 + p2) / 2
        effect = abs(p1 - p2)
        
        n_per_group = ((z_alpha * np.sqrt(2 * p_avg * (1 - p_avg)) +
                       z_beta * np.sqrt(p1 * (1 - p1) + p2 * (1 - p2))) ** 2) / (effect ** 2)
        
        return {"n_per_group": int(np.ceil(n_per_group)), "total": int(np.ceil(n_per_group * 2))}
    
    def survival_logrank(self, hazard_ratio, alpha=0.05, power=0.8, p_event=0.5):
        z_alpha = stats.norm.ppf(1 - alpha/2)
        z_beta = stats.norm.ppf(power)
        
        # Schoenfeld formula for 1:1 allocation: total events E = 4*(z_a + z_b)^2 / log(HR)^2
        events_total = 4 * ((z_alpha + z_beta) ** 2) / (np.log(hazard_ratio) ** 2)
        events_per_group = events_total / 2
        n_per_group = int(np.ceil(events_per_group / p_event))
        
        return {
            "events_per_group": int(np.ceil(events_per_group)),
            "total_events": int(np.ceil(events_total)),
            "n_per_group": n_per_group,
            "total_n": int(n_per_group * 2)
        }
    
    def anova(self, f, k, alpha=0.05, power=0.8):
        z_alpha = stats.norm.ppf(1 - alpha)
        z_beta = stats.norm.ppf(power)
        
        n_per_group = ((z_alpha + z_beta) ** 2 * 2) / (f ** 2)
        return {"n_per_group": int(np.ceil(n_per_group)), "total": int(np.ceil(n_per_group * k)), "k": k}
    
    def noninferiority(self, delta, sigma, alpha=0.025, power=0.8, margin=0):
        z_alpha = stats.norm.ppf(1 - alpha)
        z_beta = stats.norm.ppf(power)
        
        n_per_group = ((z_alpha + z_beta) ** 2 * 2 * (sigma ** 2)) / ((delta - margin) ** 2)
        return {"n_per_group": int(np.ceil(n_per_group)), "total": int(np.ceil(n_per_group * 2))}
    
    def adjust_for_dropout(self, n, dropout_rate=0.2):
        adjusted = int(np.ceil(n / (1 - dropout_rate)))
        return {"original": n, "dropout_rate": dropout_rate, "adjusted": adjusted}
    
    def rm_anova_power(self, f, ng, nm, n_total, corr=0.5, epsilon=1.0, alpha=0.05):
        df1 = (ng - 1) * (nm - 1) * epsilon
        df2 = (n_total - ng) * (nm - 1) * epsilon
        ncp = f**2 * n_total * nm * epsilon / (ng * (1 - corr))
        f_crit = stats.f.ppf(1 - alpha, df1, df2)
        power = 1 - stats.ncf.cdf(f_crit, df1, df2, ncp)
        return power

    def rm_anova(self, f, ng, nm, power=0.8, corr=0.5, epsilon=1.0, alpha=0.05, n_per_group_min=3):
        ng = int(ng)
        nm = int(nm)
        if ng < 2:
            raise ValueError("Number of groups must be >= 2")
        if nm < 2:
            raise ValueError("Number of measurements must be >= 2")
        low = ng * n_per_group_min
        high = ng * 2000
        while low < high:
            mid = (low + high) // 2
            p = self.rm_anova_power(f, ng, nm, mid, corr, epsilon, alpha)
            if p >= power:
                high = mid
            else:
                low = mid + 1
        n_total = low
        n_per_group = n_total // ng
        realized_power = self.rm_anova_power(f, ng, nm, n_total, corr, epsilon, alpha)
        return {
            "total_n": n_total,
            "n_per_group": n_per_group,
            "effect_size_f": f,
            "num_groups": ng,
            "num_measurements": nm,
            "correlation": corr,
            "sphericity_correction": epsilon,
            "alpha": alpha,
            "target_power": power,
            "realized_power": round(realized_power, 4),
            "notes": "Test: Within-between interaction. RM-ANOVA using non-central F distribution (G*Power method)."
        }

    def power_curve(self, effect_sizes, test_func, **kwargs):
        results = []
        for es in effect_sizes:
            result = test_func(es, **kwargs)
            results.append((es, result))
        return results
