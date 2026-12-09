"""Annotate secondary-source plots with expected lines at the saved galaxy z."""
import numpy as np
from nirspec_ninja.fixed_slit.source_review import galaxy_line_guides

def annotate_lines(spectrum,spatial_axes,redshift,lower,upper):
 if redshift is None:return []
 guides=galaxy_line_guides(redshift,float(lower),float(upper));groups=[];separation=.045*(upper-lower)
 for name,position in guides:
  spectrum.axvline(position,color='#174a7e',ls='--',lw=.8,alpha=.7)
  for ax in spatial_axes:ax.axvline(position,color='#174a7e',ls='--',lw=.7,alpha=.65)
  if groups and position-groups[-1][-1][1]<separation:groups[-1].append((name,position))
  else:groups.append([(name,position)])
 for i,group in enumerate(groups):
  label=' / '.join(dict.fromkeys(v[0] for v in group));position=np.mean([v[1] for v in group]);spectrum.text(position,1.025+.08*(i%2),label,transform=spectrum.get_xaxis_transform(),ha='center',va='bottom',fontsize=9,color='#174a7e')
 spectrum.set_title(f'Expected emission-line positions at galaxy z={redshift:.4f} (not confirmed detections)',y=1.25,fontsize=10)
 spectrum.legend(loc='upper center',bbox_to_anchor=(.5,1.53),ncol=3,fontsize=8,frameon=False)
 return guides
