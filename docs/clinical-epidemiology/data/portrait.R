# Self portrait of J.M. Brophy, chapter 2 of "(Mostly) Clinical Epidemiology with R".
#
# Adapted, with very small changes, from "Pencil Scribbles" by Antonio Sanchez Chinchon
#   https://fronkonstin.com/2018/04/17/pencil-scribbles/
#   https://github.com/aschinchon/pencil-scribbles
# Original code Copyright (c) 2018 Antonio Sanchez Chinchon, MIT License.
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.
#
# This script is optional. It needs three packages that the book does not use otherwise.
# install.packages(c("imager", "TSP", "reshape2"))
#
# Put a photograph of your own (jpg or png) in the project and give its name below.

library(imager)
library(dplyr)
library(ggplot2)
library(scales)
library(TSP)

# The photograph, change the name to yours
file <- "my_photo.jpg"
if (!file.exists(file)) stop("Put a photograph in the project and give its name in 'file'.")

# Load, convert to grayscale, filter image (to convert it to bw) and sample
load.image(file) %>% 
    grayscale() %>%  
    as.matrix -> X

# Convert the matrix to data frame 
dimnames(X) = list(row = 1:nrow(X), col = 1:ncol(X))
X <- reshape2::melt(X)
colnames(X)=c("x","y","value")  

# Start ggplot
plot=ggplot()  

# This loop adds layers to the plot
for (i in 1:250)
{
    # Weighted sample of pixels
    X %>% 
        sample_n(400, weight=1-value) %>% 
        select(x,y) -> data
    
    # Compute distances and solve TSP
    as.TSP(dist(data)) %>% 
        solve_TSP(method = "arbitrary_insertion") %>% 
        as.integer() -> solution
    
    # Create a dataframe with the output of TSP
    data.frame(id=solution) %>% 
        mutate(order=row_number()) -> order
    
    # Rearrange the original points according the TSP output
    data %>% 
        mutate(id=row_number()) %>% 
        inner_join(order, by="id") %>% arrange(order) %>% 
        select(x,y) -> data_to_plot
    
    # Add a new layer to prevous plot
    plot + geom_path(aes(x,y), data=data_to_plot, alpha=runif(1, min=0, max=0.1))->plot  
}  

# The final plot (at last)
plot +
    scale_y_continuous(trans=reverse_trans())+
    coord_fixed()+
    theme_void()

# Do you like the result? Save it! (Change the filename if you want)
ggsave("my_portrait.png", dpi=600, width = 4, height = 5)
