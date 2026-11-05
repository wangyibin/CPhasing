"""Use contact abundance for placement and independent shape scoring for direction."""
import numpy as np
from .contact_model import ContactModel,cluster_stat
from .conditional_model import ConditionalModel
from . import layout as base


class ConcordanceModel(ContactModel):
    def __init__(self,data,lengths,settings):
        super().__init__(data,lengths,settings)
        self.shape=ConditionalModel(data,lengths,settings)
        self.endpoint_training_counts=self.shape.endpoint_training_counts
        self.diagnostics["objective"]="Coverage-aware contact quasi-likelihood for search; conditional contact shape and broad distance must agree at acceptance"

    def view(self,data):
        return self.shape.view(data)

    def compare(self,view,before,after,local=True):
        result=self.shape.compare(view,before,after,local)
        shape={k:result[k] for k in ("gain","standard_error","z","lower","upper")}
        broad=super().compare(view,before,after,local=False)
        result.update(broad)
        result["conditional_shape"]=shape
        data=view["data"]
        def distances(layout):
            return np.abs(base.positions(*layout,self.lengths,data["u"],data["x"])-base.positions(*layout,self.lengths,data["v"],data["y"]))
        old,new=distances(before),distances(after)
        values=data["weight"]*(base.penalty(old)-base.penalty(new))
        result["broad_distance"]=cluster_stat(values,view["inverse"],view["mass"],0.)
        result["objective"]="concordant_abundance_and_shape"
        return result
