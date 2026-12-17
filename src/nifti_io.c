#include "radc/image.h"

#include <stdlib.h>
#include <string.h>

void radc_image_free(radc_image *img)
{
    free(img->data);
    memset(img, 0, sizeof *img);
}
