# Intro to Shiny: R Ladies Workshop
# November 13, 2023
# By: Lucas Olson
# Contact info: lucas.olson@wyo.gov

# This is a Shiny web application. You can run the application by clicking
# the 'Run App' button above.
#
# Find out more about building applications with Shiny here:
#
#    http://shiny.rstudio.com/
#
library(shiny)
library(dplyr)
library(echarts4r)
data<-iris

# Define the user interface for your application
ui <- fluidPage(
  
  title = "R Ladies Workshop", #Name for the webpage (on tab)

    # Application title
    titlePanel(title = span("R Ladies Workshop", 
                            img(src = "flower.png", 
                                height = 100)
                            )
    ),

    #Sidebar with a slider input for number of bins
    sidebarLayout(
        sidebarPanel(
          selectInput(inputId = "sp", #Give the input an id
                      label = "Species", #Name for ui
                      choices = unique(data$Species) #choices for drop down sidebar
                      ),
          width = 2
          ),

        # Show a plot in the user interface
        mainPanel(
          echarts4r::echarts4rOutput("Plot", height = 700)
           )
        )
    )


# Define server logic 
server <- function(input, output) {
  
    output$Plot <- echarts4r::renderEcharts4r({
      
      #Create a filter based on your select input drop down above
      # data<-data %>%
      #   filter(Species == input$sp)
      
      #do some manipulating to get a predicted line
      mod<- lm(Petal.Width ~ Petal.Length, data = data)
      dat<-data %>% 
        mutate(fitted = predict(mod))
      
      #Use echarts4r to plot the data in your user interface
      dat %>% 
        echarts4r::e_charts(Petal.Length) %>% 
        echarts4r::e_scatter(Petal.Width, 
                             symbol = "circle",
                             legend = FALSE) %>% 
        echarts4r::e_line(fitted,
                          symbol = 'none',
                          name = 'Prediction') %>% 
        echarts4r::e_color(color = c('blue','green')) %>% 
        echarts4r::e_y_axis(
          name = "Petal Width",
          nameLocation = "center",
          nameGap = 50,
          nameTextStyle = list(
            color = '#0571b0',
            fontSize = 28),
          axisLabel = list(
            fontSize = 17
          ),
          min = (min(dat$Petal.Width))
        ) %>%
        echarts4r::e_x_axis(
          name = "Petal Length",
          nameLocation = "center",
          nameGap = 30,
          axisLabel = list(
            fontSize = 17
            ),
          min = (min(dat$Petal.Length)),
          nameTextStyle = list(
            color = '#0571b0',
            fontSize = 28)
        ) %>%
        echarts4r::e_tooltip() %>%
        echarts4r::e_toolbox() %>%
        echarts4r::e_tooltip(
          trigger = "none",
          axisPointer = list(type = "cross")
        ) %>%
        echarts4r::e_toolbox_feature(c("saveAsImage", "restore", "dataZoom")) %>%
        echarts4r::e_dims(height = "auto", width = "1200")
      
    })
    
}

# Run the application 
shinyApp(ui = ui, server = server)
