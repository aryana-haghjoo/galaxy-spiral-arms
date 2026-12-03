import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams['mathtext.fontset']='stix'; plt.rcParams['font.family']='STIXGeneral'
INK='#1B1E33'
E = {
 'jeans_stars': r'$\partial_t \Sigma + \nabla\!\cdot(\Sigma\mathbf{v}) = 0,\qquad \partial_t\mathbf{v} + (\mathbf{v}\!\cdot\!\nabla)\mathbf{v} = -\nabla\Phi - \frac{1}{\Sigma}\nabla(\Sigma\,\sigma^2)$',
 'euler_gas':   r'$\partial_t \Sigma + \nabla\!\cdot(\Sigma\mathbf{v}) = 0,\qquad \partial_t\mathbf{v} + (\mathbf{v}\!\cdot\!\nabla)\mathbf{v} = -\nabla\Phi - \frac{1}{\Sigma}\nabla(\Sigma\,c_s^2)$',
 'dispersion':  r'$(\omega - m\Omega)^2 = \kappa^2 - 2\pi G\Sigma|k| + c_s^2 k^2$',
 'toomre':      r'$Q_{\rm gas} = \frac{c_s\,\kappa}{\pi G\Sigma}\qquad Q_\star = \frac{\sigma\,\kappa}{3.36\,G\Sigma}$',
 'poisson':     r'$\Phi_{\rm disk}(\mathbf{x}) = -G\!\int\!\frac{\Sigma(\mathbf{y})\,d^2y}{\sqrt{|\mathbf{x}-\mathbf{y}|^2+\epsilon^2}}$',
 'mpred':       r'$\lambda_{\rm crit} = \frac{4\pi^2 G\Sigma}{\kappa^2},\qquad m \approx \frac{2\pi r}{2\,\lambda_{\rm crit}}$',
 'qsetup':      r'$\Sigma(r) = \frac{c_s\,\kappa(r)}{\pi G Q}$',
 'momentum':    r'$\partial_t(\rho\mathbf{v}) + \nabla\!\cdot(\rho\mathbf{v}\mathbf{v}) + c_s^2\nabla\rho = -\rho\nabla(\Phi_0+\Phi_1) - 2\rho\,\mathbf{\Omega}_p\!\times\!\mathbf{v} + \rho\,\Omega_p^2\,\mathbf{r}$',
 'continuity':  r'$\partial_t\rho + \nabla\!\cdot(\rho\mathbf{v}) = 0$',
 'jump':        r'$D = \frac{\rho_2}{\rho_1} = \mathcal{M}_1^2\quad(\gamma\to 1)$',
 'mach':        r'$\mathcal{M}_\perp \simeq \frac{(v_c-\Omega_p r)\,\sin i}{c_s}$',
}
for k,s in E.items():
    fig=plt.figure(figsize=(0.01,0.01)); fig.text(0,0,s,fontsize=30,color=INK)
    fig.savefig(f'eqs/eq_{k}.png',dpi=200,transparent=True,bbox_inches='tight',pad_inches=0.06); plt.close(fig)
