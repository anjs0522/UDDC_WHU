/**
 * @file products_internal.h
 * @brief Internal loaders used by products.c for the optional/auxiliary products.
 */
#ifndef UDUC_PRODUCTS_INTERNAL_H
#define UDUC_PRODUCTS_INTERNAL_H

#include "uduc.h"

int uduc_load_nav(uduc_products_t *products, const char *path);
void uduc_nav_free(uduc_products_t *products);
void uduc_nav_print_summary(const uduc_products_t *products);

int uduc_load_antex(uduc_products_t *products, const char *path);
void uduc_antex_free(uduc_products_t *products);
void uduc_antex_print_summary(const uduc_products_t *products);

int uduc_load_gim(uduc_products_t *products, const char *path);
void uduc_gim_free(uduc_products_t *products);
void uduc_gim_print_summary(const uduc_products_t *products);

#endif /* UDUC_PRODUCTS_INTERNAL_H */
